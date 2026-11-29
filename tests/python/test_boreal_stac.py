"""Run with python -m unittest discover -s tests/python -p test_boreal_stac.py.

Uses tiny real COGs, including custom Albers and a dateline-crossing tile.
STAC schema validation requires network access on the first run.
"""
import csv
import importlib.util
import json
import shutil
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np
import pystac
import rasterio
from rasterio.transform import from_origin
from shapely.geometry import shape

LIB = Path(__file__).resolve().parents[2] / 'lib'
spec = importlib.util.spec_from_file_location('write_boreal_stac', LIB / 'write_boreal_stac.py')
writer = importlib.util.module_from_spec(spec)
spec.loader.exec_module(writer)
ALBERS = '+proj=aea +lat_0=40 +lon_0=180 +lat_1=50 +lat_2=70 +ellps=GRS80 +towgs84=0,0,0,0,0,0,0 +units=m +no_defs'


class STACTest(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory(prefix='boreal STAC ')
        self.root = Path(self.tmp.name).resolve()

    def tearDown(self):
        self.tmp.cleanup()

    def fixture(self, product='AGB', crs=ALBERS, transform=None, validation=True):
        out = self.root / str(len(list(self.root.iterdir())))
        out.mkdir()
        stem = 'boreal_test_2024_0002910'
        raster = out / (stem + '.tif')
        with rasterio.open(raster, 'w', driver='COG', width=32, height=32,
                           count=2, dtype='float32', crs=crs,
                           transform=transform or from_origin(1000000, 3000000, 30, 30),
                           nodata=-9999) as dst:
            dst.write(np.ones((2, 32, 32), dtype='float32'))
            dst.descriptions = ('mean_agbd', 'std_agbd') if product=='AGB' else ('mean_ht','std_ht')
        files = {'map': raster.name, 'run_metadata': stem + '_run_metadata.json',
                 'training': stem + '_train.parquet', 'biomass_models': stem + '_biomass_models.csv',
                 'model_stats': stem + '_model_stats.csv', 'validation': stem + '_val.csv',
                 'ensemble_stats': stem + '_ensemble_stats.csv', 'by_lc': stem + '_by_lc.csv',
                 'north': stem + '_north.csv'}
        # These assets aren't parsed by the catalog writer; test opaque data bytes.
        for key in ('training','model_stats','by_lc') + (('validation','ensemble_stats') if validation else ()):
            (out/files[key]).write_bytes(b'test asset bytes\n')
        fields = ['role','source','file_md5','coefficient_seed','n_iters','iteration_1',
                  'draw_scheme','rng_kind','normal_kind','sample_kind','r_version','mass_version',
                  'platform','lapack','correction_factor']
        models = {}
        with (out/files['biomass_models']).open('w') as stream:
            csv_writer = csv.DictWriter(stream, fieldnames=fields)
            csv_writer.writeheader()
            for role in ('DBT','ENT','WORLD'):
                row = dict.fromkeys(fields,'test')
                row.update(role=role, source=f's3://models/{role}.rds', file_md5='a'*32,
                           coefficient_seed=27183, n_iters=3,
                           correction_factor='fixed from original fitted.values')
                csv_writer.writerow(row)
                models[role] = dict(source=row['source'], file_md5=row['file_md5'],
                    formula='sqrt(AGBD) ~ RH_98', coefficient_names=['(Intercept)','RH_98'],
                    original_coefficients={'(Intercept)':1,'RH_98':2}, covariance=[[1,0],[0,1]],
                    coefficient_draws=[[1,2],[1.1,2.1],[0.9,1.9]],
                    residual_variance=3, correction_factor=1.02)
        metadata = dict(schema_version=1, tile_num=2910, year=2024, predict_var=product,
            parameters=dict(coefficient_seed=27183, n_iters=3, ntree=50),
            predictors=['Red','slope'], input_paths={'hls_path':'staged hls.tif'},
            samples={'training':{'count':100},'validation':{'count':10 if validation else 0}},
            uncertainty='Sample standard deviation across RF iterations, not a confidence interval',
            biomass_models=models, outputs=files,
            runtime={'r_version':'4.3.3','software':{'MASS':'7.3','randomForest':'4.7'}})
        path=out/files['run_metadata']; path.write_text(json.dumps(metadata))
        return out,path

    def run_writer(self,out,tile_num=2910):
        # A read-free metadata path: statistics/histograms would scan raster pixels.
        with patch.object(writer.rio_stac.stac,'get_raster_info',side_effect=AssertionError('pixel scan')):
            return writer.write_stac(out,tile_num=tile_num,atl08_year_list='2019 2024',
                                      atl08_index='labels.csv',tile_grid='grid.gpkg',tile_field='tile_num')

    def test_custom_crs_bands_provenance_and_portable_catalog(self):
        out,path=self.fixture()
        before=(out/'boreal_test_2024_0002910.tif').read_bytes()
        result=self.run_writer(out)
        catalog=pystac.Catalog.from_file(result['stac_catalog'])
        self.assertEqual(catalog.validate_all(),1)
        item=next(catalog.get_items())
        self.assertIsNone(item.datetime)
        self.assertEqual(item.properties['end_datetime'],'2024-12-31T23:59:59Z')
        self.assertIn('Albers',item.properties['proj:wkt2'])
        self.assertEqual(item.properties['proj:shape'],[32,32])
        self.assertEqual(item.properties['boreal:label_merge']['atl08_years'],[2019,2024])
        model=item.properties['boreal:biomass_models']['DBT']
        self.assertEqual(model['original_coefficients']['RH_98'],2)
        self.assertEqual(model['source'],'s3://models/DBT.rds')
        self.assertEqual(model['correction_factor'],1.02)
        self.assertEqual(model['correction_factor_policy'],'fixed from original fitted.values')
        self.assertNotIn('coefficient_draws',model)
        self.assertIn('coefficient_draws',json.loads(path.read_text())['biomass_models']['DBT'])
        bands=item.assets['agb'].extra_fields['raster:bands']
        self.assertEqual([b['name'] for b in bands],['mean_agbd','std_agbd'])
        self.assertEqual([b['unit'] for b in bands],['Mg/ha','Mg/ha'])
        self.assertEqual(bands[0]['nodata'],-9999)
        self.assertIn('before',item.assets['training'].description)
        self.assertNotIn('north',item.assets)
        self.assertFalse(any(k.startswith('maap-dps:') or k in ('created','processing:version') for k in item.properties))
        for json_path in (out/'catalog.json',Path(result['stac_item'])):
            obj=json.loads(json_path.read_text())
            for link in obj['links']:
                self.assertFalse(Path(link['href']).is_absolute(),link)
                self.assertNotEqual(link['rel'],'self')
            for asset in obj.get('assets',{}).values():
                self.assertFalse(Path(asset['href']).is_absolute(),asset)
        moved=self.root/'relocated'; shutil.copytree(out,moved)
        relocated=pystac.Catalog.from_file(str(moved/'catalog.json'))
        for asset in next(relocated.get_items()).assets.values():
            self.assertTrue(Path(asset.get_absolute_href()).is_file())
        self.assertEqual(before,(out/'boreal_test_2024_0002910.tif').read_bytes())
        with self.assertRaises(FileExistsError): self.run_writer(out)

    def test_height_without_validation(self):
        out,_=self.fixture(product='Ht',validation=False)
        result=self.run_writer(out)
        item=pystac.Item.from_file(result['stac_item'])
        self.assertIn('height',item.assets)
        self.assertNotIn('validation',item.assets)
        self.assertEqual(item.assets['height'].extra_fields['raster:bands'][1]['unit'],'m')
        self.assertIn('Mean canopy height',item.assets['by_lc'].description)

    def test_dateline_geometry(self):
        out,_=self.fixture(crs='EPSG:4326',transform=from_origin(179.6,65,0.025,0.025))
        item=pystac.Item.from_file(self.run_writer(out)['stac_item'])
        self.assertEqual(item.geometry['type'],'MultiPolygon')
        self.assertTrue(shape(item.geometry).is_valid)
        self.assertGreater(item.bbox[0],item.bbox[2])
        self.assertLess(360-item.bbox[0]+item.bbox[2],2)

    def test_repeated_runs_have_distinct_ids(self):
        first,_=self.fixture();second,_=self.fixture()
        self.assertNotEqual(self.run_writer(first)['stac_item_id'],self.run_writer(second)['stac_item_id'])

    def test_inconsistent_and_missing_metadata_fail_before_catalog(self):
        for change in ('tile','seed','checksum','missing','ambiguous','outside'):
            with self.subTest(change=change):
                out,path=self.fixture();metadata=json.loads(path.read_text())
                if change=='tile': metadata['tile_num']=9999
                elif change=='seed': metadata['parameters']['coefficient_seed']=123
                elif change=='checksum': metadata['biomass_models']['ENT']['file_md5']='b'*32
                elif change=='missing': (out/metadata['outputs']['map']).unlink()
                elif change=='ambiguous': (out/'other_run_metadata.json').write_text('{}')
                elif change=='outside': metadata['outputs']['map']='../outside.tif'
                path.write_text(json.dumps(metadata))
                with self.assertRaises((ValueError,FileNotFoundError)): self.run_writer(out)
                self.assertFalse((out/'catalog.json').exists())

    def test_incorrect_raster_layout_or_bands_fail(self):
        for change in ('not_cog','band_order'):
            with self.subTest(change=change):
                out,path=self.fixture();raster=out/json.loads(path.read_text())['outputs']['map']
                with rasterio.open(raster) as src:
                    profile=src.profile; data=src.read(); names=src.descriptions
                raster.unlink()
                profile.update(driver='GTiff' if change=='not_cog' else 'COG')
                with rasterio.open(raster,'w',**profile) as dst:
                    dst.write(data);dst.descriptions=names if change=='not_cog' else names[::-1]
                with self.assertRaises(ValueError): self.run_writer(out)
                self.assertFalse((out/'catalog.json').exists())


if __name__=='__main__':
    unittest.main()
