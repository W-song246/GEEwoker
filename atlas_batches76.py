"""Bounded, resumable computation using the unchanged national SUHI method.

Only scalar heights and sufficient statistics cross a batch boundary. Every
batch is checked against its exact geometry, month and method before reuse.
The final raster graph contains monthly LST and rural reference scalars, and
does not repeat the terrain reductions.
"""
import hashlib
import json
import math
from pathlib import Path

BATCH_REVISION = 'province-batches76-v1'


def atomic_json(path, value):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + '.tmp')
    tmp.write_text(json.dumps(value, ensure_ascii=False, allow_nan=False,
                              separators=(',', ':')), 'utf8')
    tmp.replace(path)


def fingerprint(features, phase, epoch, year=None, month=None):
    payload = [BATCH_REVISION, phase, epoch, year, month, features]
    return hashlib.sha256(json.dumps(payload, sort_keys=True,
                                    separators=(',', ':')).encode()).hexdigest()


def checked_rows(rows, features):
    expected = {f['properties']['code'] for f in features}
    if not isinstance(rows, list) or any(not isinstance(r, dict) for r in rows):
        raise ValueError('Batch result must contain all administrative units')
    codes = [r.get('code') for r in rows]
    if len(codes) != len(expected) or set(codes) != expected:
        raise ValueError('Incomplete or duplicate administrative batch result')
    return rows


def cached_rows(path, signature, features, compute):
    """A failed request never replaces a completed, validated cache entry."""
    path = Path(path)
    from atlas_cache76 import remote_enabled, remote
    durable = remote_enabled()
    key = '/'.join(path.parts[path.parts.index('batches76')+1:]) if durable else None
    if durable:
        cloud = remote('read', key)
        if isinstance(cloud, dict) and cloud.get('signature') == signature:
            try:
                rows = checked_rows(cloud['rows'], features)
            except (ValueError, KeyError, TypeError):
                pass
            else:
                atomic_json(path, cloud)
                return rows
    reusable = None
    try:
        saved = json.loads(path.read_text('utf8'))
        if saved['signature'] == signature:
            reusable = checked_rows(saved['rows'], features)
    except (OSError, ValueError, KeyError, TypeError):
        pass
    if reusable is not None:
        if durable:
            remote('write', key, saved)
        return reusable
    rows = checked_rows(compute(), features)
    saved = {'signature': signature, 'rows': rows}
    atomic_json(path, saved)
    if durable:
        remote('write', key, saved)
    return rows


def reduction_too_large(error):
    reason = str(getattr(error, 'detail', error)).lower()
    return any(text in reason for text in (
        'reprojection output too large', 'computation timed out', 'deadline exceeded'))


def grid_sums(image, feature, projection, path, phase, epoch, year, month,
              request, progress, max_tile_cells=256):
    """Reduce a large polygon in native-grid tiles and sum sufficient statistics."""
    import ee
    info = request(projection.getInfo)
    sx, shear_x, origin_x, shear_y, sy, origin_y = info['transform']
    if shear_x or shear_y or sx <= 0 or sy >= 0:
        raise ValueError('Expected an axis-aligned MODIS grid')
    crs = ee.Projection(info['crs'])
    error_margin = 0.05
    original = ee.Geometry(feature['geometry'])
    coords = request(original.bounds(error_margin, crs).coordinates().getInfo)[0]
    cols = [(x-origin_x)/sx for x, _ in coords]
    rows = [(y-origin_y)/sy for _, y in coords]
    extent = (math.floor(min(cols)), math.floor(min(rows)),
              math.ceil(max(cols)), math.ceil(max(rows)))
    code = feature['properties']['code']

    def accumulate(bounds, suffix=''):
        x0, y0, x1, y1 = bounds
        key = str(path.stem).split('-root', 1)[0] + f'-{code}-grid' + suffix
        target = path.with_name(key + '.json')
        tile_feature = {**feature, 'native_grid': [info, bounds]}
        signature = fingerprint([tile_feature], phase, epoch, year, month)

        def compute():
            def split():
                if x1-x0 >= y1-y0:
                    middle = (x0+x1)//2
                    extents = [(x0,y0,middle,y1), (middle,y0,x1,y1)]
                else:
                    middle = (y0+y1)//2
                    extents = [(x0,y0,x1,middle), (x0,middle,x1,y1)]
                a, b = (accumulate(part, suffix + f'-{index}')
                        for index, part in enumerate(extents))
                return {band: (a.get(band) or 0) + (b.get(band) or 0)
                        for band in (a.keys() | b.keys()) - {'code'}}

            size = max(x1-x0, y1-y0)
            if size > max_tile_cells:
                totals = split()
            else:
                rectangle = ee.Geometry.Rectangle(
                    [origin_x+x0*sx, origin_y+y1*sy,
                     origin_x+x1*sx, origin_y+y0*sy], crs, False)
                intersection = original.intersection(rectangle, error_margin, crs)
                reduced = image.reduceRegion(ee.Reducer.sum(), intersection,
                                             crs=info['crs'], crsTransform=info['transform'],
                                             maxPixels=1_000_000, tileScale=16)
                try:
                    totals = request(ee.Dictionary(ee.Algorithms.If(
                        intersection.area(error_margin, crs).gt(0), reduced, {})).getInfo)
                except Exception as error:
                    if size <= 16 or not reduction_too_large(error):
                        raise
                    totals = split()
            return [{'code': code, **totals}]

        return cached_rows(target, signature, [tile_feature], compute)[0]

    progress(code + ' 按MODIS原生网格分块计算')
    return accumulate(extent)


def statistics(features, projection, urban, rural, dem, slope, composite,
               cache, epoch, year, month, progress=print, request=None):
    """Two bounded reductions per province, with separate height/month caches."""
    import ee
    request = request or (lambda fn: fn())
    cache = Path(cache)
    province = features[0]['properties']['province']
    if any(f['properties']['province'] != province for f in features):
        raise ValueError('Expected one province per batch')
    geometry = {f['properties']['code']: f['geometry'] for f in features}

    def bounded_reduction(image, reducer, batch, path, phase):
        def run():
            if len(batch)>6:
                middle=len(batch)//2
                return (bounded_reduction(image,reducer,batch[:middle],path.with_name(path.stem+'-0.json'),phase)
                        +bounded_reduction(image,reducer,batch[middle:],path.with_name(path.stem+'-1.json'),phase))
            try:
                result = request(lambda: image(batch).reduceRegions(
                    collection=ee.FeatureCollection(batch), reducer=reducer,
                    crs=projection, tileScale=16).map(lambda f: f.setGeometry(None)).getInfo())
                return [f['properties'] for f in result['features']]
            except Exception as error:
                if not reduction_too_large(error):
                    progress(province + ' 未完成的行政单元：' + ','.join(f['properties']['code'] for f in batch))
                    raise
                if len(batch) == 1:
                    stack = image(batch)
                    if phase=='height':
                        stack = stack.rename('elevation_sum').addBands(
                            ee.Image.constant(1).updateMask(stack.mask()).rename('elevation_weight'))
                    totals = grid_sums(stack, batch[0], projection, path,
                                       phase, epoch, year if phase=='monthly' else None,
                                       month if phase=='monthly' else None, request, progress)
                    if phase=='height':
                        weight = totals.get('elevation_weight') or 0
                        return [{'code': totals['code'],
                                 'mean': (totals.get('elevation_sum') or 0)/weight if weight else None}]
                    return [totals]
                progress(province + ' 请求范围超限，拆分为行政单元小批次：' + str(len(batch)))
                # Split the feature list, without clipping any city geometry or
                # averaging already-averaged values. Its scientific support is
                # exactly the same, only the request batch becomes smaller.
                middle = len(batch)//2
                return (bounded_reduction(image, reducer, batch[:middle],
                                          path.with_name(path.stem+'-0.json'), phase)
                        + bounded_reduction(image, reducer, batch[middle:],
                                            path.with_name(path.stem+'-1.json'), phase))
        rows = cached_rows(path, fingerprint(batch, phase, epoch,
                                            year if phase=='monthly' else None,
                                            month if phase=='monthly' else None), batch, run)
        progress(province+' '+('高程' if phase=='height' else '月统计')+'批次已保存：'+str(len(rows))+'个单元')
        return rows

    def heights():
        progress(province + ' 城区平均高程')
        return bounded_reduction(lambda batch: dem.updateMask(urban), ee.Reducer.mean(),
                                 features, cache/'heights'/f'{epoch}-{province}-root.json', 'height')

    height_rows = cached_rows(
        cache / 'heights' / f'{epoch}-{province}.json',
        fingerprint(features, 'height', epoch), features, heights)
    height_features = [
        ee.Feature(ee.Geometry(geometry[r['code']]), {'mean': r['mean']})
        for r in height_rows if r.get('mean') is not None]
    height_fc = ee.FeatureCollection(height_features)
    reference_height = height_fc.reduceToImage(
        ['mean'], ee.Reducer.first()).setDefaultProjection(projection)
    def monthly_image(batch):
        matched_rural = (rural.And(dem.subtract(reference_height).abs().lte(100))
                         .And(slope.lte(5)))
        area = ee.Image.pixelArea()
        stack = (area.updateMask(urban).rename('urban_total')
                 .addBands(area.updateMask(matched_rural).rename('rural_total')))
        for part in ('day', 'night'):
            image = composite.select(part)
            for label, mask in [('urban', urban), ('rural', matched_rural)]:
                valid = area.updateMask(mask).updateMask(image.mask())
                stack = (stack.addBands(valid.rename(part + '_' + label + '_area'))
                         .addBands(image.multiply(valid).rename(part + '_' + label + '_sum')))
        return stack

    def monthly():
        progress(province + ' 昼夜月合成城乡统计')
        return bounded_reduction(monthly_image, ee.Reducer.sum(), features,
                                 cache/f'{year}-{month:02}'/f'{province}-root.json', 'monthly')

    return cached_rows(
        cache / f'{year}-{month:02}' / f'{province}.json',
        fingerprint(features, 'monthly', epoch, year, month), features, monthly)


def all_statistics(features, projection, urban, rural, dem, slope, composite,
                   folder, epoch, year, month, progress=print, request=None):
    grouped = {}
    for feature in features:
        grouped.setdefault(feature['properties']['province'], []).append(feature)
    result = []
    for index, (province, batch) in enumerate(grouped.items(), 1):
        progress(f'分省计算 {index}/{len(grouped)} · {province} · {len(batch)}个单元')
        result.extend(statistics(batch, projection, urban, rural, dem, slope,
                                 composite, Path(folder) / 'batches76', epoch,
                                 year, month, progress, request))
        progress(f'省级统计已保存 {index}/{len(grouped)} · 累计{len(result)}个单元')
    return checked_rows(result, features)
