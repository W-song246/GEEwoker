"""Measured SUHI targets, attributed raster layers and original-grid predictors."""
import base64, copy, hashlib, json, math, re, threading, time
from datetime import timedelta
from pathlib import Path
from fastapi import HTTPException
import ee
import numeric_observations46 as n
from numeric_observations46 import _heat_envelope50, _heat_collection50, _heat_stats_path50
from typing import Literal

class LegacyQuery63(n.temperature.ExplorerQuery):
    reference: Literal['matched', 'ring'] = 'matched'
    thermal_period: Literal['day', 'night'] = 'day'
city = n.city
temperature = n.temperature
_stack_lock63 = threading.RLock()
_stacks63 = {}
_gdp_cache63 = {}
PALETTES63 = {'uhi_frequency27': ['102c50', '298eaa', 'f3ce65', 'e14b35'], 'suhi_c': ['2455a4', '55b8dc', 'f7f7e9', 'ffb256', 'c32d35'], 'lst_c': ['173f96', '53b8e8', '9fe3cb', 'ffe68a', 'ef754e', 'bb2847'], 'ndvi': ['e8d8b0', 'bbdb65', '58b330', '176b2a'], 'ndbi': ['32999b', 'f1ead0', 'b7644b'], 'tree_fraction': ['eee4bd', '87bc4b', '125c31'], 'built_fraction': ['f3edda', 'de8f55', '8e3d36'], 'built_surface_fraction': ['f3edda', 'de8f55', '8e3d36'], 'water_fraction': ['edf8fa', '60b7d1', '1355a4'], 'building_height_m': ['182a6d', '7048a5', 'd96b73', 'f9d37a'], 'population_density_km2': ['e9e5f0', 'ac8cc2', '693b91', '32175c'], 'gdp_density_ppp_km2': ['f5ebc5', 'e9af4a', 'd36736', '8c2446'], 'elevation_m': ['326d68', 'afbb7c', 'b58d63', 'e6e0db'], 'slope_deg': ['e8e9b6', 'b3b36b', '8a643f'], 'albedo': ['243e68', 'a1b8d0', 'f6f2da']}
FIXED63 = {'uhi_frequency27': [0, 100], 'suhi_c': [-8, 8], 'lst_c': [-20, 50], 'ndvi': [-0.2, 1], 'ndbi': [-1, 1], 'tree_fraction': [0, 1], 'built_fraction': [0, 1], 'built_surface_fraction': [0, 1], 'water_fraction': [0, 1], 'building_height_m': [0, 40], 'population_density_km2': [0, 20000], 'gdp_density_ppp_km2': [0, 1000000000.0], 'elevation_m': [0, 1500], 'slope_deg': [0, 40], 'albedo': [0, 1]}
UNITS63 = {'uhi_frequency27': '%', 'suhi_c': '℃', 'lst_c': '℃', 'ndvi': 'NDVI', 'ndbi': 'NDBI', 'tree_fraction': '比例', 'built_fraction': '比例', 'built_surface_fraction': '比例', 'water_fraction': '比例', 'building_height_m': 'm', 'population_density_km2': '人/km²', 'gdp_density_ppp_km2': '2017国际美元PPP/km²', 'elevation_m': 'm', 'slope_deg': '°', 'albedo': '反照率'}
_statistics_locks63 = [threading.RLock() for _ in range(32)]

def _statistics63(query):
    clean = LegacyQuery63.model_validate({k: v for k, v in query.model_dump().items() if k in ('city', 'district', 'metric', 'start', 'end', 'reference', 'thermal_period')})
    path = _heat_stats_path50(clean)
    with _statistics_locks63[int(hashlib.sha256(str(path).encode()).hexdigest()[:8], 16) % len(_statistics_locks63)]:
        try:
            from datetime import date
            saved = json.loads(path.read_text('utf8'))
            age = time.time() - path.stat().st_mtime
            lifetime = 90 * 86400 if clean.end < date.today().replace(day=1) else 6 * 3600
            revision = n.RING_HEAT50 if clean.reference == 'ring' else n.HEAT_REVISION49
            if (0 <= age <= lifetime and saved.get('source_mode') == 'live'
                    and saved.get('boundary_revision') == n.BOUNDARY_REVISION
                    and saved.get('method_revision') == revision
                    and saved.get('statistics_revision') == n.FAST_HEAT50
                    and saved.get('city') == clean.city and saved.get('district') == clean.district
                    and saved.get('start') == clean.start.isoformat() and saved.get('end') == clean.end.isoformat()):
                return {**saved, 'shared_statistics_cache': True}
        except (OSError, ValueError, TypeError):
            pass
        return n.heat50_statistics(clean)

def _gdp63(query, projection):
    year = min(2020, max(1990, query.start.year // 5 * 5))
    asset = 'projects/sat-io/open-datasets/GRIDDED_HDI_GDP/total_gdp_perCapita_1990_2020_30arcsec'
    source = {'id': 'gdp_density_ppp_km2', 'title': 'Kummu 等 全球网格GDP经济密度背景', 'dataset': asset, 'year': year, 'resolution_m': 1000, 'unit': UNITS63['gdp_density_ppp_km2'], 'url': 'https://gee-community-catalog.org/projects/gridded_gdp_hdi/', 'citation': 'Kummu et al. 2025, doi:10.1038/s41597-025-04487-x; GEE community catalog, CC BY 4.0', 'quality': '30角秒网格GDP（PPP）除以像元面积；使用历史基线，不解释为当月经济活动或人为排热'}
    try:
        if asset not in _gdp_cache63:
            _gdp_cache63[asset] = ee.Image(asset).bandNames().getInfo()
        bands = _gdp_cache63[asset]
        candidates = [b for b in bands if re.search('(?<!\\d)' + str(year) + '(?!\\d)', b)]
        if len(candidates) != 1:
            raise ValueError('GDP year band unavailable')
        raw = ee.Image(asset).select(candidates[0])
        density = raw.divide(ee.Image.pixelArea()).multiply(1000000.0).updateMask(raw.gte(0)).rename('gdp_density_ppp_km2').setDefaultProjection(raw.projection())
        return (density, source)
    except Exception:
        return (None, {**source, 'available': False, 'quality': '当前公开GDP图层未能取得匹配年份；其余因子继续计算，报告如实保留缺口。'})

def stack63(query):
    raw = query.model_dump(mode='json')
    raw = {k: v for k, v in raw.items() if k not in ('factor', 'display', 'product')}
    key = json.dumps(raw, sort_keys=True)
    with _stack_lock63:
        if key not in _stacks63:
            if len(_stacks63) >= 8:
                _stacks63.pop(next(iter(_stacks63)))
            _stacks63[key] = _build_stack63(query)
        return _stacks63[key]

def _build_stack63(query):
    began = time.monotonic()
    d = _heat_envelope50(query, 'heat50_factors63')
    geo = d['reference']
    b = d['bounds']
    extent = ee.Geometry.Rectangle([b[0][1], b[0][0], b[1][1], b[1][0]], geodesic=False)
    zones = ee.FeatureCollection([ee.Feature(ee.Geometry(geo['urban'])), ee.Feature(ee.Geometry(geo['rural']))])
    area = zones.geometry(1)
    projection = ee.ImageCollection(city.DATASET).first().select('LST_Day_1km').projection()
    start = query.start.isoformat()
    end = (query.end + timedelta(days=1)).isoformat()
    days = (query.end - query.start).days + 1

    def native(image):
        return image.reduceResolution(reducer=ee.Reducer.mean(), maxPixels=4096).reproject(projection)
    stats = _statistics63(query)
    period = getattr(query, 'thermal_period', 'day')
    valid = [r for r in stats['night_daily' if period == 'night' else 'daily'] if r['paired_valid']]
    if not valid:
        raise HTTPException(422, '所选昼夜时段没有城郊共同有效日期，无法配对热岛因子。')
    references = ee.Dictionary({r['date']: r['rural_c'] for r in valid})
    dates = [r['date'] for r in valid]
    observed = _heat_collection50(query, extent, statistics=stats).map(lambda im: im.set('research_date63', im.date().format('YYYY-MM-dd'))).filter(ee.Filter.inList('research_date63', dates))
    lst = observed.select(period)
    mean = lst.mean().rename('lst_c').setDefaultProjection(projection)
    suhi = observed.map(lambda im: im.select(period).subtract(ee.Number(references.get(im.date().format('YYYY-MM-dd')))).rename('suhi_c').toFloat()).mean().setDefaultProjection(projection)
    support = lst.count().gte(max(1, math.ceil(len(valid) * 0.2)))
    mean = mean.updateMask(support).addBands(suhi.updateMask(support))

    def reflectance(im):
        qa = im.select('StateQA')
        bandqa = im.select('QA')
        good = qa.bitwiseAnd(3).eq(0).And(qa.rightShift(2).bitwiseAnd(1).eq(0)).And(qa.rightShift(8).bitwiseAnd(3).eq(0)).And(qa.rightShift(10).bitwiseAnd(1).eq(0)).And(qa.rightShift(12).bitwiseAnd(1).eq(0)).And(qa.rightShift(15).bitwiseAnd(1).eq(0)).And(bandqa.rightShift(6).bitwiseAnd(15).eq(0)).And(bandqa.rightShift(22).bitwiseAnd(15).eq(0))
        nir = im.select('sur_refl_b02').multiply(0.0001)
        swir = im.select('sur_refl_b06').multiply(0.0001)
        den = swir.add(nir)
        return swir.subtract(nir).divide(den).rename('ndbi').updateMask(good.And(den.abs().gt(0.001))).setDefaultProjection(im.select('sur_refl_b02').projection())

    def vegetation(im):
        v = im.select('NDVI').multiply(0.0001)
        return v.updateMask(im.select('SummaryQA').eq(0).And(v.gte(-0.2)).And(v.lte(1))).rename('ndvi').setDefaultProjection(im.select('NDVI').projection())

    def albedo(im):
        v = im.select('Albedo_WSA_shortwave').multiply(0.001)
        return v.updateMask(im.select('BRDF_Albedo_Band_Mandatory_Quality_shortwave').eq(0).And(v.gte(0)).And(v.lte(1))).rename('albedo').setDefaultProjection(im.select('Albedo_WSA_shortwave').projection())
    collections = {'ndvi': ee.ImageCollection('MODIS/061/MOD13Q1').filterDate((query.start - timedelta(days=15)).isoformat(), end).filterBounds(extent).map(vegetation), 'ndbi': ee.ImageCollection('MODIS/061/MOD09A1').filterDate((query.start - timedelta(days=7)).isoformat(), end).filterBounds(extent).map(reflectance), 'albedo': ee.ImageCollection('MODIS/061/MCD43A3').filterDate(start, end).filterBounds(extent).map(albedo)}
    sizes = ee.Dictionary({k: v.size() for k, v in collections.items()}).getInfo()
    stack = mean
    display_stack = mean
    available = []
    for name, collection in collections.items():
        if sizes[name]:
            first = ee.Image(collection.first())
            composite = collection.mean().setDefaultProjection(first.projection())
            stack = stack.addBands(native(composite))
            display_stack = display_stack.addBands(composite)
            available.append(name)
    land = ee.ImageCollection('MODIS/061/MCD12Q1').filter(ee.Filter.calendarRange(2001, min(2024, query.start.year), 'year')).sort('system:time_start', False).first()
    land = ee.Image(land)
    lc = land.select('LC_Type1')
    landyear = int(land.date().format('YYYY').getInfo())
    for name, mask in [('tree_fraction', lc.gte(1).And(lc.lte(5))), ('built_fraction', lc.eq(13)), ('water_fraction', lc.eq(17))]:
        layer = mask.updateMask(lc.gte(1).And(lc.lte(17))).toFloat().rename(name)
        stack = stack.addBands(native(layer))
        display_stack = display_stack.addBands(layer)
        available.append(name)
    dem = ee.Image('USGS/SRTMGL1_003').select('elevation')
    stack = stack.addBands(native(dem.rename('elevation_m'))).addBands(native(ee.Terrain.slope(dem).rename('slope_deg')))
    available += ['elevation_m', 'slope_deg']
    built = ee.Image('JRC/GHSL/P2023A/GHS_BUILT_S/' + str(geo['epoch'])).select('built_surface')
    built_fraction = built.divide(ee.Image.pixelArea()).clamp(0, 1).rename('built_surface_fraction').setDefaultProjection(built.projection())
    stack = stack.addBands(native(built_fraction))
    available.append('built_surface_fraction')
    from population_policy44 import load_population
    population,pop_source=load_population(query)
    density = population.divide(ee.Image.pixelArea()).multiply(1000000.0).rename('population_density_km2').setDefaultProjection(population.projection())
    # The constrained annual product may mask source cells. Never estimate
    # their population as zero or extrapolate density into incomplete grids.
    population_coverage=native(population.mask().unmask(0).setDefaultProjection(population.projection()))
    stack = stack.addBands(native(density).updateMask(population_coverage.gte(.99)))
    available.append('population_density_km2')
    height = ee.Image('JRC/GHSL/P2023A/GHS_BUILT_H/2018').select('built_height')
    height = height.updateMask(height.gte(0)).rename('building_height_m')
    stack = stack.addBands(native(height))
    available.append('building_height_m')
    gdp, gdp_source = _gdp63(query, projection)
    if gdp is not None:
        stack = stack.addBands(native(gdp))
        available.append('gdp_density_ppp_km2')
    display_stack = display_stack.addBands(dem.rename('elevation_m')).addBands(ee.Terrain.slope(dem).rename('slope_deg')).addBands(built_fraction).addBands(density).addBands(height)
    if gdp is not None:
        display_stack = display_stack.addBands(gdp)
    stack = stack.addBands(ee.Image.pixelLonLat()).addBands(ee.Image.pixelCoordinates(projection).rename(['grid_x', 'grid_y'])).clipToCollection(zones)
    sources = [{'id': 'lst_c', 'title': 'MOD11A1 日地表温度', 'dataset': city.DATASET, 'resolution_m': 1000, 'url': 'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD11A1', 'quality': n.HEAT_QUALITY_TEXT40 + '；网格覆盖至少20%的共同有效日期'}, {'id': 'ndvi', 'title': 'MOD13Q1 植被指数', 'dataset': 'MODIS/061/MOD13Q1', 'resolution_m': 250, 'url': 'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD13Q1', 'quality': 'SummaryQA=0；16天合成，与查询时段重叠的记录'}, {'id': 'ndbi', 'title': 'MOD09A1 建成区光谱指数', 'dataset': 'MODIS/061/MOD09A1', 'resolution_m': 500, 'url': 'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD09A1', 'quality': '清空、无阴影/卷云/雪；NIR/SWIR最高质量；(SWIR−NIR)/(SWIR+NIR)'}, {'id': 'albedo', 'title': 'MCD43A3 短波白天空反照率', 'dataset': 'MODIS/061/MCD43A3', 'resolution_m': 500, 'url': 'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MCD43A3', 'quality': '完整BRDF反演；以记录日期为中心的16天窗口，仅用于回顾性因子分析'}, {'id': 'landcover', 'title': 'MCD12Q1 地表覆盖分类', 'dataset': 'MODIS/061/MCD12Q1', 'year': landyear, 'resolution_m': 500, 'url': 'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MCD12Q1', 'quality': '森林1—5类、建成13类、水体17类；分类面积占比，不等于精确不透水面/建筑密度'}, {'id': 'terrain', 'title': 'SRTM 高程与坡度', 'dataset': 'USGS/SRTMGL1_003', 'resolution_m': 30, 'url': 'https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003', 'quality': '原始高程与推导坡度按面积聚合'}]
    sources.extend([{'id': 'built_surface_fraction', 'title': 'GHSL 建成地表面积占比基线', 'dataset': 'JRC/GHSL/P2023A/GHS_BUILT_S', 'year': geo['epoch'], 'resolution_m': 100, 'url': 'https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_BUILT_S', 'quality': '建成面积m²除以原网格面积，再按面积聚合；使用' + str(geo['epoch']) + '年基线，未使用2025/2030外推'}, {'id': 'population_density_km2', 'title': 'GHSL 估算人口密度背景', 'dataset': 'JRC/GHSL/P2023A/GHS_POP', 'year': geo['epoch'], 'resolution_m': 100, 'url': 'https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_POP', 'quality': '原网格人数除以原网格面积，转为人/km²后面积加权聚合；' + str(geo['epoch']) + '年估算基线，不将抽样密度相加为总人数'}])
    sources[-1].update(pop_source,quality=pop_source['quality']+'；同温度网格人口覆盖不足99%排除')
    sources.append({'id': 'building_height_m', 'title': 'GHSL 网格平均建筑高度', 'dataset': 'JRC/GHSL/P2023A/GHS_BUILT_H', 'year': 2018, 'resolution_m': 100, 'unit': 'm', 'url': 'https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_BUILT_H', 'quality': '网格平均建筑高度；按面积聚合到温度原生网格'})
    sources.append(gdp_source)
    d.update(sources=sources, features=available, target='suhi_c', thermal_period=period, paired_dates=dates, sampling={'seed': 5011, 'maximum': 2400, 'grid': 'MOD11A1 original projection and transform', 'resolution_m': 1000, 'resampling': '细网格因子按面积平均到温度原生网格；温度不重采样', 'missing': '缺失因子保持为空；相关分析分别使用各因子的有效配对，不填造像元。', 'domain': '城区及其郊区参考范围', 'aggregation': '先逐日减同日郊区均温，再按有效日期聚合；每个网格保留其有效观测', 'landcover_year': landyear, 'days': days, 'paired_days': len(dates)})
    return (d, stack, display_stack, extent, area, projection)

def _native_view63(query, factor, d, scope):
    """Render each source on its own grid, even without valid thermal pairs."""

    def reflectance(im):
        qa = im.select('StateQA')
        bandqa = im.select('QA')
        good = qa.bitwiseAnd(3).eq(0).And(qa.rightShift(2).bitwiseAnd(1).eq(0)).And(qa.rightShift(8).bitwiseAnd(3).eq(0)).And(qa.rightShift(10).bitwiseAnd(1).eq(0)).And(qa.rightShift(12).bitwiseAnd(1).eq(0)).And(qa.rightShift(15).bitwiseAnd(1).eq(0)).And(bandqa.rightShift(6).bitwiseAnd(15).eq(0)).And(bandqa.rightShift(22).bitwiseAnd(15).eq(0))
        nir = im.select('sur_refl_b02').multiply(0.0001)
        swir = im.select('sur_refl_b06').multiply(0.0001)
        den = swir.add(nir)
        return swir.subtract(nir).divide(den).rename('ndbi').updateMask(good.And(den.abs().gt(0.001))).setDefaultProjection(im.select('sur_refl_b02').projection())

    def vegetation(im):
        v = im.select('NDVI').multiply(0.0001)
        return v.updateMask(im.select('SummaryQA').eq(0).And(v.gte(-0.2)).And(v.lte(1))).rename('ndvi').setDefaultProjection(im.select('NDVI').projection())

    def albedo(im):
        v = im.select('Albedo_WSA_shortwave').multiply(0.001)
        return v.updateMask(im.select('BRDF_Albedo_Band_Mandatory_Quality_shortwave').eq(0).And(v.gte(0)).And(v.lte(1))).rename('albedo').setDefaultProjection(im.select('Albedo_WSA_shortwave').projection())
    start = query.start.isoformat()
    end = (query.end + timedelta(days=1)).isoformat()
    epoch = d['reference']['epoch']
    catalog = {'ndvi': ('MODIS/061/MOD13Q1', 'MOD13Q1 植被指数', 250, 'SummaryQA=0；16天合成，与查询时段重叠的原始250m观测'), 'ndbi': ('MODIS/061/MOD09A1', 'MOD09A1 建成光谱指数', 500, '清空、无阴影/卷云/雪；NIR/SWIR最高质量；原始500m观测'), 'albedo': ('MODIS/061/MCD43A3', 'MCD43A3 短波白天空反照率', 500, '完整BRDF反演；以记录日期为中心的16天窗口，仅用于回顾性分析')}
    if factor in catalog:
        dataset, title, resolution, quality = catalog[factor]
        offset = {'ndvi': 15, 'ndbi': 7, 'albedo': 0}[factor]
        collection = ee.ImageCollection(dataset).filterDate((query.start - timedelta(days=offset)).isoformat(), end).filterBounds(scope)
        if not collection.size().getInfo():
            raise HTTPException(422, '所选时段没有' + title + '源观测。')
        mapper = {'ndvi': vegetation, 'ndbi': reflectance, 'albedo': albedo}[factor]
        images = collection.map(mapper)
        image = images.mean().setDefaultProjection(ee.Image(images.first()).projection())
        source = {'id': factor, 'title': title, 'dataset': dataset, 'resolution_m': resolution, 'unit': UNITS63[factor], 'quality': quality, 'url': 'https://developers.google.com/earth-engine/datasets/catalog/' + dataset.replace('/', '_')}
        dates = collection.map(lambda im: im.set('source_date63', im.date().format('YYYY-MM-dd'))).aggregate_array('source_date63').getInfo()
        return (image, [source], dates, False)
    if factor in ('suhi_c','lst_c','uhi_frequency27'):
        stats = _statistics63(query)
        period = getattr(query, 'thermal_period', 'day')
        valid = [r for r in stats['night_daily' if period == 'night' else 'daily'] if r['paired_valid']]
        if not valid:
            raise HTTPException(422, '该时段没有城郊共同有效日期，不能生成热岛专题影像。背景因子专题仍可查看。')
        dates = [r['date'] for r in valid]
        refs = ee.Dictionary({r['date']: r['rural_c'] for r in valid})
        projection = ee.ImageCollection(city.DATASET).first().select('LST_Day_1km').projection()
        observations = _heat_collection50(query, scope, statistics=stats).map(lambda im: im.set('date63', im.date().format('YYYY-MM-dd'))).filter(ee.Filter.inList('date63', dates))
        temperature = observations.select(period)
        image = observations.map(lambda im: im.select(period).subtract(ee.Number(refs.get(im.date().format('YYYY-MM-dd')))).rename('suhi_c').toFloat()).mean() if factor == 'suhi_c' else temperature.mean().rename('lst_c')
        if factor=='uhi_frequency27':
            threshold=float(getattr(query,'frequency_threshold27',1.))
            minimum=int(getattr(query,'minimum_observations27',3))
            differences=observations.map(lambda im:im.select(period).subtract(ee.Number(refs.get(im.date().format('YYYY-MM-dd')))).rename('uhi').toFloat())
            count=differences.count()
            image=differences.map(lambda im:im.gt(threshold)).sum().divide(count).multiply(100).updateMask(count.gte(minimum)).rename(factor)
            image=image.setDefaultProjection(projection)
        else:
            image = image.setDefaultProjection(projection).updateMask(temperature.count().gte(max(1, math.ceil(len(dates) * 0.2))))
        return (image, [{'id': factor, 'title': 'MOD11A1 同日城郊参考的地表热岛' if factor == 'suhi_c' else 'MOD11A1 地表温度', 'dataset': city.DATASET, 'resolution_m': 1000, 'unit': '%' if factor=='uhi_frequency27' else '℃', 'quality': ('阈值>'+str(getattr(query,'frequency_threshold27',1.))+'℃；每个网格至少'+str(getattr(query,'minimum_observations27',3))+'次有效观测；分母为本网格有效观测次数') if factor=='uhi_frequency27' else n.HEAT_QUALITY_TEXT40 + '；每个显示网格至少覆盖20%的共同有效日期', 'url': 'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MOD11A1'}], dates, False)
    if factor in ('tree_fraction', 'built_fraction', 'water_fraction'):
        if query.start.year < 2001:
            raise HTTPException(422, 'MCD12Q1地表覆盖从2001年开始；本时段该专题不可用，其余专题继续显示。')
        land = ee.Image(ee.ImageCollection('MODIS/061/MCD12Q1').filter(ee.Filter.calendarRange(2001, min(2024, query.start.year), 'year')).sort('system:time_start', False).first())
        lc = land.select('LC_Type1')
        year = int(land.date().format('YYYY').getInfo())
        image = {'tree_fraction': lc.gte(1).And(lc.lte(5)), 'built_fraction': lc.eq(13), 'water_fraction': lc.eq(17)}[factor].updateMask(lc.gte(1).And(lc.lte(17))).toFloat().rename(factor)
        source = {'id': factor, 'title': 'MCD12Q1 地表覆盖分类专题', 'dataset': 'MODIS/061/MCD12Q1', 'year': year, 'resolution_m': 500, 'quality': '森林1—5类、建成13类、水体17类；原始500m分类网格，模型按面积聚合为比例', 'url': 'https://developers.google.com/earth-engine/datasets/catalog/MODIS_061_MCD12Q1'}
    elif factor in ('elevation_m', 'slope_deg'):
        dem = ee.Image('USGS/SRTMGL1_003').select('elevation')
        image = (ee.Terrain.slope(dem) if factor == 'slope_deg' else dem).rename(factor)
        source = {'id': factor, 'title': 'SRTM 高程与坡度', 'dataset': 'USGS/SRTMGL1_003', 'year': 2000, 'resolution_m': 30, 'quality': '原始高程与推导坡度，显示保留30m网格；分析按面积聚合', 'url': 'https://developers.google.com/earth-engine/datasets/catalog/USGS_SRTMGL1_003'}
    elif factor == 'building_height_m':
        image = ee.Image('JRC/GHSL/P2023A/GHS_BUILT_H/2018').select('built_height')
        image = image.updateMask(image.gte(0)).rename(factor)
        source = {'id': factor, 'title': 'GHSL 网格平均建筑高度', 'dataset': 'JRC/GHSL/P2023A/GHS_BUILT_H', 'year': 2018, 'resolution_m': 100, 'quality': '原始100m网格平均建筑高度，不等于单栋楼高；模型按面积聚合', 'url': 'https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_BUILT_H'}
    elif factor in ('built_surface_fraction', 'population_density_km2'):
        is_population = factor == 'population_density_km2'
        if is_population:
            from population_policy44 import load_population
            raw,source=load_population(query)
        else:
            dataset='JRC/GHSL/P2023A/GHS_BUILT_S'
            raw=ee.Image(dataset+'/'+str(epoch)).select('built_surface')
            raw=raw.updateMask(raw.gte(0))
            source={'id':factor,'title':'GHSL 建成地表面积占比','dataset':dataset,'year':epoch,'resolution_m':100,'quality':'建成面积m²/原网格面积；显示原始100m网格','url':'https://developers.google.com/earth-engine/datasets/catalog/'+dataset.replace('/','_')}
        image = raw.divide(ee.Image.pixelArea()).multiply(1000000.0 if is_population else 1).rename(factor).setDefaultProjection(raw.projection())
    elif factor == 'gdp_density_ppp_km2':
        image, source = _gdp63(query, None)
        if image is None:
            raise HTTPException(422, source['quality'])
    else:
        raise HTTPException(422, '该因子暂无专题显示接口。')
    source['unit'] = UNITS63[factor]
    return (image, [source], [], True)

def heat50_factors63(query, download_map=None):
    began = time.monotonic()
    d, stack, _, extent, area, projection = stack63(query)
    # Choose the original MODIS cells once, before evaluating fine-resolution
    # predictor bands. Sampling the entire multi-resolution stack over the
    # whole city inflated the working tiles for long date ranges.
    stack=stack.addBands(ee.Image.pixelArea().rename('cell_area_m2').setDefaultProjection(projection))
    target = ['lst_c', 'suhi_c', 'longitude', 'latitude', 'grid_x', 'grid_y','cell_area_m2']
    raw = stack.select(target).sample(region=extent, projection=projection, numPixels=2400, seed=5011, dropNulls=False, tileScale=8, geometries=False).getInfo()
    rows = []
    for feature in raw['features']:
        p = feature['properties']
        if all((isinstance(p.get(k), (int, float)) and math.isfinite(p[k]) for k in ('lst_c', 'suhi_c', 'longitude', 'latitude'))):
            rows.append({k: v for k, v in p.items() if isinstance(v, (int, float)) and math.isfinite(v)})
    if not rows:
        raise HTTPException(422, '本时段没有有效热岛网格样本。')
    # All groups use identical pixel centers and a left join. A missing
    # predictor never drops an otherwise valid thermal observation or turns
    # into a fabricated zero. The transport sentinel is discarded here.
    points = ee.FeatureCollection([ee.Feature(ee.Geometry.Point([r['longitude'], r['latitude']]), {'sample_id63': i}) for i, r in enumerate(rows)])
    sentinel = -1e30
    features = list(d['features'])

    def sample_group(names):
        try:
            # Cast before unmask: integer predictor bands otherwise clamp
            # -1e30 to an int64 minimum, which looks finite downstream.
            image = stack.select(names).toDouble().unmask(sentinel, sameFootprint=False)
            sampled = image.sampleRegions(collection=points, properties=['sample_id63'], projection=projection, tileScale=16, geometries=False).getInfo()
        except ee.EEException as error:
            if len(names) > 1 and any(s in str(error).lower() for s in ('memory', 'capacity', 'timeout', 'timed out')):
                middle = len(names) // 2
                sample_group(names[:middle])
                sample_group(names[middle:])
                return
            raise
        for feature in sampled['features']:
            props = feature['properties']
            index = int(props['sample_id63'])
            for name in names:
                value = props.get(name)
                if isinstance(value, (int, float)) and math.isfinite(value) and value > -1e29:
                    rows[index][name] = value

    for index in range(0, len(features), 3):
        sample_group(features[index:index + 3])
    d['sampling'].update(execution='fixed-native-cells-factor-batches-v5-double', group_size=3, missing='每个因子在同一批原生温度网格独立取值；缺测仍为空，不删除其他有效因子的样本。')
    return {**{k: v for k, v in d.items() if k not in ('reference', 'urban_feature', 'rural_feature', 'geometry')}, 'operation': 'heat50_factors63', 'observation_quality_revision': n.FAST_HEAT50, 'source_mode': 'live', 'status': 'ready', 'rows': rows, 'sample_count': len(rows), 'target': 'suhi_c', 'elapsed_seconds': round(time.monotonic() - began, 3)}

def _landsat63(query):
    if query.start.year < 2013:
        raise HTTPException(422, '精细专题影像从2013年开始；可切换连续监测产品。')
    if getattr(query, 'thermal_period', 'day') != 'day':
        raise HTTPException(422, 'Landsat精细专题为白天过境观测；夜间请使用MODIS产品。')
    d = _heat_envelope50(query, 'heat50_layer63')
    feature, _ = city.city_boundary(query.city, query.district)
    scope = ee.Geometry(feature['geometry'])
    rural = ee.Geometry(d['reference']['rural'])
    collection = ee.ImageCollection('LANDSAT/LC08/C02/T1_L2').merge(ee.ImageCollection('LANDSAT/LC09/C02/T1_L2')).filterDate(query.start.isoformat(), (query.end + timedelta(days=1)).isoformat()).filterBounds(scope).filter(ee.Filter.eq('PROCESSING_LEVEL', 'L2SP'))
    if not collection.size().getInfo():
        raise HTTPException(422, '本时段没有可用的Landsat地表温度影像。')
    projection = ee.Image(collection.first()).select('ST_B10').projection().atScale(100)

    def prepare(im):
        good = im.select('QA_PIXEL').bitwiseAnd(63).eq(0).And(im.select('QA_RADSAT').eq(0))
        temp = im.select('ST_B10').multiply(0.00341802).add(149).subtract(273.15).updateMask(good.And(im.select('ST_QA').multiply(0.01).lte(2))).rename('lst_c')
        red = im.select('SR_B4').multiply(2.75e-05).add(-0.2)
        nir = im.select('SR_B5').multiply(2.75e-05).add(-0.2)
        swir = im.select('SR_B6').multiply(2.75e-05).add(-0.2)
        green = im.select('SR_B3').multiply(2.75e-05).add(-0.2)
        optical = nir.subtract(red).divide(nir.add(red)).rename('ndvi').addBands(swir.subtract(nir).divide(swir.add(nir)).rename('ndbi')).addBands(green.subtract(swir).divide(green.add(swir)).rename('mndwi')).updateMask(good)
        native = temp.reduceResolution(reducer=ee.Reducer.mean(), maxPixels=64).reproject(projection)
        reduced = native.reduceRegion(reducer=ee.Reducer.mean().combine(ee.Reducer.count(), sharedInputs=True), geometry=rural, crs=projection, maxPixels=20000000.0, tileScale=4)
        total = ee.Image.constant(1).rename('support').reduceRegion(reducer=ee.Reducer.count(), geometry=rural, crs=projection, maxPixels=20000000.0, tileScale=4).get('support')
        count = ee.Number(reduced.get('lst_c_count', 0))
        ok = count.gte(5).And(count.divide(ee.Number(total).max(1)).gte(0.2))
        value = ee.Algorithms.If(ok, reduced.get('lst_c_mean'), None)
        suhi = native.subtract(ee.Number(ee.Algorithms.If(ok, reduced.get('lst_c_mean'), 0))).rename('suhi_c').updateMask(ee.Image.constant(ok))
        return native.addBands(suhi).addBands(optical).toFloat().set('rural_ref63', value).set('scene_date63', im.date().format('YYYY-MM-dd'))
    prepared = collection.map(prepare).filter(ee.Filter.notNull(['rural_ref63']))
    dates = prepared.aggregate_array('scene_date63').getInfo()
    if not dates:
        raise HTTPException(422, '本时段Landsat郊区参考观测不足，无法生成可核验的精细热岛图。')
    optical_projection = ee.Image(collection.first()).select('SR_B4').projection()
    bands = prepared.select(['lst_c', 'suhi_c']).mean().setDefaultProjection(projection).addBands(prepared.select(['ndvi', 'ndbi', 'mndwi']).mean().setDefaultProjection(optical_projection))
    return (d, bands, scope, projection, dates)

def heat50_layer63(query, download_map):
    began = time.monotonic()
    factor = getattr(query, 'factor', 'suhi_c')
    if factor=='population_exposure39':return population_exposure39(query,download_map)
    product = getattr(query, 'product', 'modis')
    display = getattr(query, 'display', 'local')
    if factor not in PALETTES63 and factor != 'mndwi':
        raise HTTPException(422, '未知因子图层。')
    background = False
    if product == 'landsat':
        if factor not in ('suhi_c', 'lst_c', 'ndvi', 'ndbi', 'mndwi'):
            raise HTTPException(422, '该因子使用对应专题的原始数据产品。')
        d, bands, scope, projection, dates = _landsat63(query)
        sources = [{'id': factor, 'title': 'Landsat 8/9 同景质量筛选专题', 'dataset': 'LANDSAT/LC08/C02/T1_L2 + LC09', 'resolution_m': 100 if factor in ('lst_c', 'suhi_c') else 30, 'unit': '等级' if display=='grades' else UNITS63.get(factor, 'MNDWI'), 'url': 'https://developers.google.com/earth-engine/datasets/catalog/LANDSAT_LC09_C02_T1_L2', 'quality': '白天过境；温度原始热红外100m、产品30m，计算使用100m网格；逐景减同景郊区均温后聚合'}]
    else:
        feature, filename = city.city_boundary(query.city, query.district)
        scope = ee.Geometry(feature['geometry'])
        if factor in ('suhi_c','lst_c','uhi_frequency27'):
            d = _heat_envelope50(query, 'heat50_layer63')
        else:
            city.validate_period(query)
            d = {**temperature.metadata(query, 'heat50_layer63'), 'boundary_revision': n.BOUNDARY_REVISION, 'boundary_code': str(feature['properties']['adcode']), 'boundary_geometry_sha256': hashlib.sha256(json.dumps(feature['geometry'], sort_keys=True, separators=(',', ':'), ensure_ascii=False, allow_nan=False).encode()).hexdigest(), 'method_revision': n.RING_HEAT50 if getattr(query, 'reference', 'matched') == 'ring' else n.HEAT_REVISION49, 'display_method_revision': 'native-factor-display63-v5', 'reference': {'epoch': min(2020, max(1975, query.start.year // 5 * 5))}}
        bands, sources, dates, background = _native_view63(query, factor, d, scope)
        projection = bands.projection()
    image = bands.select(factor).clip(scope).rename('value')
    if factor not in ('suhi_c', 'lst_c'):
        projection = bands.select(factor).projection()
    reducer=ee.Reducer.percentile([2,50,98]).combine(ee.Reducer.minMax(),sharedInputs=True).combine(ee.Reducer.mean(),sharedInputs=True).combine(ee.Reducer.stdDev(),sharedInputs=True).combine(ee.Reducer.histogram(maxBuckets=32),sharedInputs=True).combine(ee.Reducer.count(),sharedInputs=True).unweighted()
    distribution_request=image.reduceRegion(reducer=reducer,geometry=scope,crs=projection,maxPixels=30000000,tileScale=4)
    from homepage_gee import canonical_children
    children=canonical_children(d['boundary_code']) if not query.district and factor in ('suhi_c','uhi_frequency27') else []
    district_features=[ee.Feature(v['geometry'],{'code':str(v['properties'].get('adcode','')),'name':v['properties'].get('name','')}) for v in children[:64] if v.get('geometry')]
    district_summary=[]

    grid_summary={}
    if factor=='suhi_c' and product=='modis':
        area=ee.Image.pixelArea().updateMask(image.mask()).setDefaultProjection(projection)
        classes={'cold':image.lt(0),'weak':image.gte(0).And(image.lt(1)),'moderate':image.gte(1).And(image.lt(2)),'strong':image.gte(2)}
        areas=area.rename('valid')
        counts=image.rename('valid')
        for name,condition in classes.items():
            areas=areas.addBands(area.updateMask(condition).rename(name))
            counts=counts.addBands(image.updateMask(condition).rename(name))
        requests27={'scope_area_m2':scope.area(1),'distribution':distribution_request,'areas':areas.reduceRegion(reducer=ee.Reducer.sum(),geometry=scope,crs=projection,maxPixels=30000000,tileScale=4),'counts':counts.reduceRegion(reducer=ee.Reducer.count(),geometry=scope,crs=projection,maxPixels=30000000,tileScale=4)}
        if district_features:
            district_reducer=ee.Reducer.mean().combine(ee.Reducer.percentile([25,50,75]),sharedInputs=True).combine(ee.Reducer.minMax(),sharedInputs=True).combine(ee.Reducer.count(),sharedInputs=True).unweighted()
            requests27['districts']=image.reduceRegions(collection=ee.FeatureCollection(district_features),reducer=district_reducer,crs=projection,tileScale=4).map(lambda f:ee.Feature(None,f.toDictionary())).toList(64)
        requests27['district_areas']=areas.reduceRegions(collection=ee.FeatureCollection(district_features),reducer=ee.Reducer.sum(),crs=projection,tileScale=4).map(lambda f:ee.Feature(None,f.toDictionary())).toList(64)
        packed=ee.Dictionary(requests27).getInfo()
        for item in packed.get('districts',[]):
            v=item.get('properties',item);ar=next((a.get('properties',a) for a in packed.get('district_areas',[]) if a.get('properties',a).get('code')==v.get('code')),{});denominator=ar.get('valid') or 0
            district_summary.append({'code':v.get('code'),'name':v.get('name'),'mean_c':v.get('mean',v.get('value_mean')),'count':v.get('count',v.get('value_count')) or 0,'minimum_c':v.get('min',v.get('value_min')),'maximum_c':v.get('max',v.get('value_max')),'q25_c':v.get('p25',v.get('value_p25')),'median_c':v.get('p50',v.get('value_p50')),'q75_c':v.get('p75',v.get('value_p75')),'strong_area_m2':ar.get('strong') or 0,'valid_area_m2':denominator,'strong_fraction':(ar.get('strong') or 0)/denominator if denominator else None,'definition':'本研究城市整体郊区参考下的区县内有效原生网格分布；不同于各区县单独划城乡参考的城乡温差'})

        distribution=packed['distribution'];den=packed['areas'].get('valid') or 0
        grid_summary={'revision':'native-grid-science27-v2-unweighted-counts','distribution_weighting':'原生网格按中心点、等权统计；面积另用pixelArea与边界交集加权','population':'研究范围内原生MODIS有效网格，非行政区县均值','denominator':'有效观测网格与研究范围交集面积；缺测排除','scope_area_m2':packed['scope_area_m2'],'coverage_fraction':den/packed['scope_area_m2'] if packed['scope_area_m2'] else None,'valid_area_m2':den,'valid_cells':packed['counts'].get('valid',0),'classes':[{'id':name,'label':label,'interval':interval,'area_m2':packed['areas'].get(name) or 0,'fraction':(packed['areas'].get(name) or 0)/den if den else None,'cells':packed['counts'].get(name) or 0} for name,label,interval in [('cold','冷岛','<0℃'),('weak','弱热岛','0≤ΔT<1℃'),('moderate','中热岛','1≤ΔT<2℃'),('strong','强热岛','ΔT≥2℃')]],'classification':'平台研究分级，不表述为国际统一标准','districts':district_summary,'box_sample':'区县内时段平均热岛的原生有效网格，箱体为25/50/75百分位，须端为最小/最大'}
    elif factor=='uhi_frequency27' and district_features:
        frequency_districts=image.reduceRegions(collection=ee.FeatureCollection(district_features),reducer=ee.Reducer.mean().combine(ee.Reducer.count(),sharedInputs=True).unweighted(),crs=projection,tileScale=4).map(lambda f:ee.Feature(None,f.toDictionary())).toList(64)
        packed=ee.Dictionary({'distribution':distribution_request,'districts':frequency_districts}).getInfo();distribution=packed['distribution']
        district_summary=[{'code':v.get('properties',v).get('code'),'name':v.get('properties',v).get('name'),'frequency_percent':v.get('properties',v).get('mean',v.get('properties',v).get('value_mean')),'valid_grid_count':v.get('properties',v).get('count',v.get('properties',v).get('value_count')) or 0,'definition':'最低有效观测约束后，各网格热岛频率的区县内均值'} for v in packed['districts']]
    else:distribution=distribution_request.getInfo()
    if not distribution.get('value_count'):
        raise HTTPException(422, '所选因子在当前研究范围没有有效像元。')
    low = distribution.get('value_p2')
    high = distribution.get('value_p98')
    categorical = factor in ('tree_fraction', 'built_fraction', 'water_fraction')
    if categorical:
        low, high = (0, 1)
    elif factor=='uhi_frequency27':
        low,high=0,100
    elif display == 'fixed':
        low, high = FIXED63.get(factor, [-1, 1])
    elif factor == 'suhi_c':
        high = max(abs(low), abs(high), 0.1)
        low = -high
    elif high - low < 1e-08:
        low -= 0.01
        high += 0.01
        if factor in ('built_surface_fraction', 'building_height_m', 'population_density_km2', 'gdp_density_ppp_km2', 'slope_deg', 'albedo'):
            low = max(0, low)
    palette = PALETTES63.get(factor, ['2455a4', 'f7f7e9', '308b76'])
    visible = image
    transform = 'linear'
    viewlow = low
    viewhigh = high
    if display == 'classified':
        colors = {'built_surface_fraction': ['091c38', 'ffaf22', 'ff3b21'], 'building_height_m': ['091c38', 'af3fff', 'ffe52b'], 'water_fraction': ['071c2e', '00baff'], 'tree_fraction': ['122136', '60d600'], 'ndvi': ['99420d', 'f9d730', '49e62a', '006428'], 'population_density_km2': ['101541', '9a23dc', 'ff692b', 'fff328'], 'gdp_density_ppp_km2': ['17143f', 'b62ec2', 'ff7425', 'fff132'], 'elevation_m': ['093f3b', '83b152', 'd2a34f', 'f5f1df'], 'slope_deg': ['112640', 'c97e20', 'fff1ad']}
        palette = colors.get(factor, palette)
        if factor in ('population_density_km2', 'gdp_density_ppp_km2', 'building_height_m'):
            low = 0.0
            viewlow = 0.0
            viewhigh = math.log1p(max(high, 0.01))
            visible = image.max(0).add(1).log()
            transform = 'log1p'
        else:
            viewlow = low
            viewhigh = high
    if display=='grades':
        if factor!='suhi_c':raise HTTPException(422,'等级专题仅用于地表热岛强度')
        visible=classify_suhi28(image)
        palette=['3288b8','dfc16f','f2a44d','e56943']
        low,high,viewlow,viewhigh=0,3,0,3
        transform='classes'
    png = download_map(visible, scope, palette=palette, minimum=viewlow, maximum=viewhigh, white_background=False)
    coords = scope.bounds(1).coordinates().getInfo()[0]
    bounds = [[min((x[1] for x in coords)), min((x[0] for x in coords))], [max((x[1] for x in coords)), max((x[0] for x in coords))]]
    source_id = 'landcover' if factor in ('tree_fraction', 'built_fraction', 'water_fraction') else 'terrain' if factor in ('elevation_m', 'slope_deg') else 'lst_c' if factor == 'suhi_c' else factor
    return {**{k: d[k] for k in ('schema', 'dataset', 'metric', 'city', 'district', 'start', 'end', 'boundary_revision', 'boundary_code', 'boundary_geometry_sha256', 'method_revision')}, 'operation': 'heat50_layer63', 'observation_quality_revision': n.FAST_HEAT50, 'source_mode': 'live', 'status': 'ready', 'map_png_base64': png, 'bounds': bounds, 'factor': factor, 'product': product, 'background': background, 'thermal_period': getattr(query, 'thermal_period', 'day'), 'display': display, 'dates': dates, 'sources': sources, 'distribution': distribution,'district_frequency27':district_summary if factor=='uhi_frequency27' else None,'grid_summary27':grid_summary,'frequency_parameters27':{'revision':'frequency27-v2-float','threshold_c':float(getattr(query,'frequency_threshold27',1.)),'minimum_observations':int(getattr(query,'minimum_observations27',3)),'definition':'逐网格热岛强度超过阈值的有效观测次数÷该网格有效观测总次数；频率不代表连续持续天数'} if factor=='uhi_frequency27' else None, 'map_scale': {'minimum': low, 'maximum': high, 'unit': '等级' if display=='grades' else UNITS63.get(factor, 'MNDWI'), 'palette': palette, 'mode': display, 'transform': transform, 'classes':['冷岛 <0℃','弱热岛 0–<1℃','中热岛 1–<2℃','强热岛 ≥2℃'] if display=='grades' else None,'rule': '原生热岛网格按0、1、2℃分级；缺测保持掩膜' if display=='grades' else '统一色标' if display == 'fixed' else '高对比专题；人口、GDP与建筑高度采用log(1+x)色阶，原始单位和数值保留' if transform == 'log1p' else '原始分类值0与1；不进行连续值插值' if categorical else '本区有效像元2—98百分位显示增强；' + ('热岛温差以0为中心；' if factor == 'suhi_c' else '') + '超出显示范围饱和着色，原始数值保留'}, 'elapsed_seconds': round(time.monotonic() - began, 3)}

def heat50_point27(query,download_map=None):
    feature,_=city.city_boundary(query.city,query.district);scope=ee.Geometry(feature['geometry'])
    factor=getattr(query,'factor','suhi_c')
    if factor not in ('suhi_c','lst_c','uhi_frequency27'):raise HTTPException(422,'该点查询只支持热岛、温度或频率')
    d=_heat_envelope50(query,'heat50_point27');image,sources,dates,_=_native_view63(query,factor,d,scope)
    point=ee.Geometry.Point([query.point_longitude27,query.point_latitude27])
    values=ee.Dictionary({'inside':scope.contains(point,1),'value':image.clip(scope).reduceRegion(reducer=ee.Reducer.first(),geometry=point,crs=image.projection(),maxPixels=1000)}).getInfo()
    if not values['inside']:raise HTTPException(422,'点击位置不在本研究行政范围内')
    return {**{k:d[k] for k in ('schema','dataset','metric','city','district','start','end','boundary_revision','boundary_code','boundary_geometry_sha256','method_revision')},'operation':'heat50_point27','observation_quality_revision':n.FAST_HEAT50,'source_mode':'live','thermal_period':query.thermal_period,'factor':factor,'value':values['value'].get(factor),'longitude':query.point_longitude27,'latitude':query.point_latitude27,'unit':UNITS63[factor],'missing':values['value'].get(factor) is None,'definition':'点击位置所在原生网格的本研究时段统计，不改变城乡参考区'}


def classify_suhi28(image):
    return image.gte(0).add(image.gte(1)).add(image.gte(2)).updateMask(image.mask())



def population_exposure39(query, download_map):
    """Population-conserving overlay on the actual MODIS grid."""
    from population_policy44 import load_population, METHOD
    began=time.monotonic()
    if getattr(query,'product','modis')!='modis':
        raise HTTPException(422,'人口热暴露使用MODIS连续观测网格。')
    d=_heat_envelope50(query,'heat50_layer63')
    feature,_=city.city_boundary(query.city,query.district)
    scope=ee.Geometry(feature['geometry'])
    heat,sources,dates,_=_native_view63(query,'suhi_c',d,scope)
    if len(dates)<3:
        raise HTTPException(422,'人口热暴露至少需要3个城郊共同有效观测日期。')
    heat=heat.select('suhi_c').clip(scope)
    projection=heat.projection()
    raw,source=load_population(query)
    epoch=source['year']
    # Aggregate persons per square metre by overlap area, then recover persons
    # on the temperature grid. Mask incomplete population coverage explicitly.
    density=raw.divide(ee.Image.pixelArea()).setDefaultProjection(raw.projection())
    aligned=density.reduceResolution(reducer=ee.Reducer.mean(),maxPixels=4096).reproject(projection)
    coverage=raw.mask().unmask(0).setDefaultProjection(raw.projection()).reduceResolution(reducer=ee.Reducer.mean(),maxPixels=4096).reproject(projection)
    eligible=coverage.gte(.99).And(heat.mask())
    population=aligned.multiply(ee.Image.pixelArea()).updateMask(eligible).rename('population')
    threshold=float(getattr(query,'frequency_threshold27',2.))
    hot=heat.gte(threshold)
    dense=aligned.multiply(1e6).gte(3000)
    overlay=hot.add(dense.multiply(2)).updateMask(eligible).rename('value')
    stack=population.addBands(population.updateMask(hot).rename('exposed_population')).addBands(population.updateMask(hot.And(dense)).rename('priority_population')).addBands(ee.Image.pixelArea().updateMask(eligible).rename('valid_area_m2')).addBands(ee.Image.pixelArea().updateMask(heat.mask()).rename('thermal_area_m2'))
    from homepage_gee import canonical_children
    children=canonical_children(d['boundary_code']) if not query.district else []
    districts=[ee.Feature(v['geometry'],{'code':str(v.get('properties',{}).get('adcode','')),'name':v.get('properties',{}).get('name','')}) for v in children[:64] if v.get('geometry')]
    options={'geometry':scope,'crs':projection,'maxPixels':20000000,'tileScale':4}
    requests={'totals':stack.reduceRegion(reducer=ee.Reducer.sum(),**options),'classes':overlay.reduceRegion(reducer=ee.Reducer.frequencyHistogram().unweighted(),**options),'bounds':scope.bounds(1).coordinates()}
    if districts:
        requests['districts']=stack.reduceRegions(collection=ee.FeatureCollection(districts),reducer=ee.Reducer.sum(),crs=projection,tileScale=4).map(lambda f:ee.Feature(None,f.toDictionary())).toList(64)
    packed=ee.Dictionary(requests).getInfo()
    totals=packed['totals']; valid=totals.get('population')
    if valid is None or not totals.get('valid_area_m2'):
        raise HTTPException(422,'当前热观测与人口背景没有共同完整覆盖网格。')
    exposed=totals.get('exposed_population') or 0
    metrics={'population_year':epoch,'heat_threshold_c':threshold,'dense_threshold_people_km2':3000,'valid_population':valid,'exposed_population':exposed,'exposed_fraction':exposed/valid if valid>0 else None,'priority_population':totals.get('priority_population') or 0,'valid_area_m2':totals['valid_area_m2'],'thermal_area_m2':totals.get('thermal_area_m2'),'coverage_fraction':totals['valid_area_m2']/totals['thermal_area_m2'] if totals.get('thermal_area_m2') else None,'districts':[],'vulnerability_status':'total_population_only','definition':'研究时段平均地表热岛强度达到自定义阈值的有效网格内GHSL基线估计人口；分母为热观测与人口共同有效覆盖范围内的基线估计人口','population_alignment':'原始人口数先转为单位面积人数，按面积加权聚合到MODIS原生网格，再乘目标网格实际面积；边界统计按交叠面积加权；人口覆盖不足99%的温度网格排除','application':'历史人口热暴露与空间治理优先区；分年龄脆弱性及气象预报数据尚未接入'}
    metrics.update(population_nature=source['data_nature'],population_dataset=source['dataset'],population_method_revision=METHOD,
                   population_fallback_reason=source.get('fallback_reason'),
                   definition='达到地表热岛阈值网格内的人口模型估计。分母为研究时段热观测及实际选用人口产品的共同有效覆盖估计人口，未覆盖网格不外推。')
    for item in packed.get('districts',[]):
        row=item.get('properties',{});total=row.get('population');value=row.get('exposed_population') or 0
        metrics['districts'].append({'code':row.get('code'),'name':row.get('name'),'valid_population':total,'exposed_population':value,'exposed_fraction':value/total if total and total>0 else None,'priority_population':row.get('priority_population') or 0})
    metrics['districts'].sort(key=lambda r:r['exposed_population'],reverse=True)
    palette=['dce9ec','e8a657','8397b6','b84948']
    png=download_map(overlay,scope,palette=palette,minimum=0,maximum=3,white_background=False)
    coords=packed['bounds'][0];bounds=[[min(v[1] for v in coords),min(v[0] for v in coords)],[max(v[1] for v in coords),max(v[0] for v in coords)]]
    source={**source,'quality':source['quality']+'；按面积守恒聚合；同热观测网格人口覆盖不足99%排除'}
    count=sum((packed.get('classes',{}).get('value',{}) or {}).values())
    return {**{k:d[k] for k in ('schema','dataset','metric','city','district','start','end','boundary_revision','boundary_code','boundary_geometry_sha256','method_revision')},'operation':'heat50_layer63','observation_quality_revision':n.FAST_HEAT50,'source_mode':'live','status':'ready','factor':'population_exposure39','product':'modis','display':getattr(query,'display','fixed'),'thermal_period':query.thermal_period,'background':False,'dates':dates,'sources':sources+[source],'bounds':bounds,'map_png_base64':png,'exposure39':metrics,'distribution':{'value_count':count,'value_min':0,'value_max':3},'map_scale':{'minimum':0,'maximum':3,'unit':'叠加类别','palette':palette,'mode':'classes','classes':['低热岛／低人口密度','高热岛／低人口密度','低热岛／高人口密度','高热岛／高人口密度'],'rule':'地表热岛阈值 '+str(threshold)+'℃；人口密度阈值3000人/km²；阈值用于研究筛选'},'elapsed_seconds':round(time.monotonic()-began,3)}
