"""Catalog completed mapBoreal outputs for automatic MAAP DPS ingestion.

Reads raster headers and small metadata files only. Run after mapBoreal_simple.R;
DPS uploads output/catalog.json, the item, and their relative asset links together.
"""

import argparse
import csv
import hashlib
import json
import math
import platform
import subprocess
import uuid
from datetime import datetime, timezone
from importlib.metadata import version
from pathlib import Path

import antimeridian
import pystac
import rasterio
import rio_stac
from pystac.extensions.raster import DataType, RasterBand, RasterExtension


ASSET_DESCRIPTIONS = {
    'run_metadata': ('Run configuration and provenance',
                     'Resolved parameters, sample-pool counts, software versions, initial RNG state, '
                     'and original RH-to-AGB coefficients, covariance matrices and all coefficient draws.'),
    'biomass_models': ('RH-to-AGB model manifest',
                       'DBT, ENT and WORLD sources and MD5 checksums, shared coefficient seed, '
                       'draw scheme, RNG settings, correction-factor policy and runtime versions.'),
    'training': ('Filtered ATL08 label pool',
                 'Filtered labels before the train/validation split; includes held-out labels '
                 'when a validation split was made. Not a training-only dataset.'),
    'validation': ('Held-out reference and prediction pairs',
                   'Current-year ATL08 reference and ensemble-map predictions at held-out locations.'),
    'model_stats': ('RF iteration diagnostics',
                    'Per-iteration out-of-bag diagnostics and predictor importance.'),
    'ensemble_stats': ('Held-out ensemble diagnostics',
                       'Validation metrics from sampling the ensemble mean map at held-out ATL08 locations.'),
}
SUMMARY_NAMES = {
    'overall': 'Overall', 'north': 'Northern', 'boreal': 'Boreal',
    'boreal_eco': 'Boreal ecoregion', 'by_lc': 'Land-cover',
    'by_slope': 'Slope', 'by_ecoregion': 'Ecoregion', 'by_country': 'Country',
}


def _read_json(path):
    def reject_nonfinite(value):
        raise ValueError(f'Non-finite JSON value: {value}')
    with path.open() as stream:
        return json.load(stream, parse_constant=reject_nonfinite)


def _output_path(output_dir, name):
    # R writes basenames, keeping every asset portable within the DPS output.
    if Path(name).name != name or name in ('', '.', '..'):
        raise ValueError(f'Output must be a basename: {name!r}')
    path = (output_dir / name).resolve()
    if path.parent != output_dir:
        raise ValueError(f'Output escapes job directory: {name!r}')
    return path


def _biomass_provenance(path, metadata):
    with path.open(newline='') as stream:
        rows = list(csv.DictReader(stream))
    if len(rows) != 3 or {row['role'] for row in rows} != {'DBT', 'ENT', 'WORLD'}:
        raise ValueError('Expected exactly one DBT, ENT and WORLD manifest row')
    models = {}
    for row in rows:
        role = row.pop('role')
        row['correction_factor_policy'] = row.pop('correction_factor')
        for field in ('coefficient_seed', 'n_iters'):
            row[field] = int(row[field])
            if row[field] != metadata['parameters'][field]:
                raise ValueError(f'Manifest {field} disagrees with run metadata')
        detail = metadata['biomass_models'][role]
        if any(row[key] != detail[key] for key in ('source', 'file_md5')):
            raise ValueError(f'{role} model source/checksum disagrees with run metadata')
        # Keep large draw matrices in the linked JSON, compact model details here.
        models[role] = {**row, **{key: detail[key] for key in (
            'formula', 'coefficient_names', 'original_coefficients',
            'residual_variance', 'correction_factor',
        )}}
    return models


def _code_provenance():
    lib = Path(__file__).resolve().parent
    hashes = {name: hashlib.sha256((lib / name).read_bytes()).hexdigest()
              for name in ('mapBoreal_simple.R', 'write_boreal_stac.py')}
    result = {'sha256': hashes}
    try:
        result['git_commit'] = subprocess.check_output(
            ['git', '-C', str(lib), 'rev-parse', 'HEAD'],
            text=True, stderr=subprocess.DEVNULL,
        ).strip()
    except (OSError, subprocess.CalledProcessError):
        pass  # DPS checkouts may omit .git; source hashes still identify the code.
    return result


def write_stac(output_dir, *, tile_num, atl08_year_list='', atl08_index='',
               tile_grid='', tile_field=''):
    output_dir = Path(output_dir).resolve()
    catalog_path = output_dir / 'catalog.json'
    if catalog_path.exists():
        raise FileExistsError('catalog.json exists; use a fresh DPS output directory')
    metadata_files = list(output_dir.glob('*_run_metadata.json'))
    if len(metadata_files) != 1:
        raise ValueError(f'Expected one completed run metadata file, found {len(metadata_files)}')
    metadata_path = metadata_files[0]
    metadata = _read_json(metadata_path)
    if metadata['schema_version'] != 1:
        raise ValueError('Unsupported run metadata schema')
    if metadata['tile_num'] != int(tile_num):
        raise ValueError('Runner tile_num disagrees with R output tile_num')
    product = {'AGB': 'agb', 'Ht': 'height'}[metadata['predict_var']]
    year = int(metadata['year'])
    files = {key: _output_path(output_dir, name)
             for key, name in metadata['outputs'].items()}
    for key in ('map', 'training', 'model_stats', 'biomass_models', 'run_metadata'):
        if not files[key].is_file():
            raise FileNotFoundError(files[key])
    if files['run_metadata'] != metadata_path:
        raise ValueError('Run metadata filename disagrees with its output manifest')
    models = _biomass_provenance(files['biomass_models'], metadata)
    start = datetime(year, 1, 1, tzinfo=timezone.utc)
    end = datetime(year, 12, 31, 23, 59, 59, tzinfo=timezone.utc)
    execution_id = uuid.uuid4().hex
    item_id = f'boreal-rf-{product}-{int(tile_num)}-{year}-{execution_id}'
    item_path = files['map'].with_suffix('.json')
    if item_path.exists():
        raise FileExistsError(item_path)
    # The UUID keeps reruns/alternative settings from overwriting each other in
    # the same DPS collection. Job tags alone do not make separate collections.
    properties = {
        'start_datetime': start.isoformat().replace('+00:00', 'Z'),
        'end_datetime': end.isoformat().replace('+00:00', 'Z'),
        'boreal:tile_num': int(tile_num), 'boreal:year': year,
        'boreal:product': product, 'boreal:execution_id': execution_id,
        'boreal:predictors': metadata['predictors'],
        'boreal:parameters': metadata['parameters'],
        'boreal:input_paths': metadata['input_paths'],
        'boreal:samples': metadata['samples'],
        'boreal:coefficient_seed': metadata['parameters']['coefficient_seed'],
        'boreal:n_iters': metadata['parameters']['n_iters'],
        'boreal:biomass_models': models,
        'boreal:uncertainty': metadata['uncertainty'],
        'boreal:label_merge': {
            'atl08_years': [int(y) for y in atl08_year_list.split()],
            'atl08_index': atl08_index, 'tile_grid': tile_grid, 'tile_field': tile_field,
        },
        'boreal:code': _code_provenance(),
        'boreal:software': {
            'R': metadata['runtime']['r_version'], **metadata['runtime']['software'],
            'Python': platform.python_version(),
            **{name: version(name) for name in ('rasterio', 'rio-stac', 'pystac', 'antimeridian')},
            'GDAL_python': rasterio.__gdal_version__,
        },
    }
    with rasterio.open(files['map']) as src:
        if src.crs is None or src.count != 2:
            raise ValueError('Expected a georeferenced two-band ensemble mean/SD raster')
        expected_names = ('mean_agbd', 'std_agbd') if product == 'agb' else ('mean_ht', 'std_ht')
        if src.descriptions != expected_names:
            raise ValueError(f'Unexpected band names/order: {src.descriptions!r}')
        is_cog = src.tags(ns='IMAGE_STRUCTURE').get('LAYOUT') == 'COG'
        if not is_cog:
            raise ValueError('Prediction is not a COG; check the R gdal_translate step')
        item = rio_stac.create_stac_item(
            src, id=item_id, input_datetime=start, properties=properties,
            asset_name=product, asset_href=str(files['map']),
            asset_media_type=pystac.MediaType.COG, asset_roles=['data'],
            with_proj=True, with_raster=False, with_eo=False, geom_densify_pts=21,
        )
        # Preserve custom Albers even when no EPSG identifier is available.
        item.properties['proj:wkt2'] = src.crs.to_wkt(version='WKT2_2019')
        bands = []
        for i, name in enumerate(expected_names):
            nodata = src.nodatavals[i]
            if nodata is not None and not math.isfinite(nodata):
                nodata = 'nan' if math.isnan(nodata) else ('inf' if nodata > 0 else '-inf')
            band = RasterBand.create(
                data_type=DataType(src.dtypes[i]), nodata=nodata,
                unit='Mg/ha' if product == 'agb' else 'm',
                scale=src.scales[i], offset=src.offsets[i],
            )
            band.properties.update(name=name, description=(
                'Ensemble mean across RF iterations' if i == 0 else metadata['uncertainty']))
            bands.append(band)
    # Annual map date, not execution date; handle dateline-crossing boreal tiles.
    item.datetime = None
    item.geometry = antimeridian.fix_shape(item.geometry, fix_winding=True)
    item.bbox = antimeridian.bbox(item.geometry)
    asset = item.assets[product]
    asset.title = 'Aboveground biomass density' if product == 'agb' else 'Canopy height'
    asset.description = 'Band 1: ensemble mean; band 2: sample standard deviation across RF iterations.'
    RasterExtension.ext(asset, add_if_missing=True).bands = bands
    for key, path in files.items():
        if key == 'map' or not path.is_file():
            continue  # Some zonal summaries/validation files are not produced for every tile.
        if key in SUMMARY_NAMES:
            title = f'{SUMMARY_NAMES[key]} summary'
            description = ('AGB totals in Pg' if product == 'agb' else 'Mean canopy height in meters')
            description += '; iter > 0 identifies an RF iteration and iter = -1 the ensemble mean map.'
            roles = ['data']
        else:
            title, description = ASSET_DESCRIPTIONS[key]
            roles = ['data'] if key in ('training', 'validation') else ['metadata']
        media_type = {'.csv': 'text/csv', '.parquet': 'application/vnd.apache.parquet',
                      '.json': pystac.MediaType.JSON}[path.suffix]
        item.add_asset(key, pystac.Asset(str(path), title=title, description=description,
                                        media_type=media_type, roles=roles))
    # DPS supplies collection, algorithm/version, username, job tag, created, and
    # dps-metadata (including original submitted URLs for DPS-staged inputs).
    catalog = pystac.Catalog(id='DPS', description='Boreal local RF ensemble tile outputs',
                             catalog_type=pystac.CatalogType.SELF_CONTAINED)
    catalog.set_self_href(str(catalog_path))
    catalog.add_item(item)
    item.set_self_href(str(item_path))
    catalog.make_all_asset_hrefs_relative()
    json.dumps(item.to_dict(), allow_nan=False)
    catalog.validate_all()
    # Write the item first: catalog.json is the DPS ingestion trigger.
    item.save_object(include_self_link=False)
    catalog.save_object(include_self_link=False)
    return {'stac_item_id': item_id, 'stac_item': str(item_path),
            'stac_catalog': str(catalog_path)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--output-dir', required=True)
    parser.add_argument('--tile-num', required=True, type=int)
    parser.add_argument('--atl08-year-list', default='')
    parser.add_argument('--atl08-index', default='')
    parser.add_argument('--tile-grid', default='')
    parser.add_argument('--tile-field', default='')
    print(json.dumps(write_stac(**vars(parser.parse_args())), indent=2))


if __name__ == '__main__':
    main()
