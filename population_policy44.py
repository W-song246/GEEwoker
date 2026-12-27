"""Annual, versioned population backgrounds with an explicitly identified GHSL fallback."""
from datetime import date
from functools import lru_cache

WORLDPOP1 = 'WorldPop/GP/100m/pop'
WORLDPOP2 = 'WorldPop/GP/100m/R2025A/v1/pop'
GHSL = 'JRC/GHSL/P2023A/GHS_POP'
DATASET = WORLDPOP2
METHOD = 'worldpop-annual-population44-v2'
# Operational coverage gate: a citywide population product must support most
# of the administrative area at the unchanged 99% per-native-grid criterion.
MIN_WORLDPOP_AREA_SUPPORT = .8


def study_year(start,end):
    first,last=date.fromisoformat(str(start)),date.fromisoformat(str(end))
    return (first+(last-first)//2).year


def country_for(city):
    text=str(city or '')
    for name,code in (('香港','HKG'),('澳门','MAC'),('台湾','TWN'),('台北','TWN'),('高雄','TWN'),('台中','TWN'),('台南','TWN'),('新北','TWN'),('桃园','TWN'),('基隆','TWN'),('新竹','TWN'),('嘉义','TWN')):
        if name in text:return code
    return 'CHN'


def fallback_for(start,end):
    return GHSL,min(2030,max(1975,study_year(start,end)//5*5))


def preferred_for(start,end):
    year=study_year(start,end)
    if 2015<=year<=2030:return WORLDPOP2,year
    if 2000<=year<2015:return WORLDPOP1,year
    return fallback_for(start,end)


def epoch_for(start,end):
    return preferred_for(start,end)[1]


def nature(epoch,dataset=None):
    if dataset==GHSL:return '人口空间投影' if epoch>2020 else '历史人口估算'
    if dataset==WORLDPOP1:return 'WorldPop 年度人口模型估算（历史产品）'
    return 'WorldPop 年度人口模型估算（普查及人口预测建模）'


def provider(dataset):
    return 'GHSL' if dataset==GHSL else 'WorldPop'


def cache_tag(operation,query):
    if operation in ('factors','heat50_factors63','scenario_suite27') or (
        operation in ('layer63','heat50_layer63') and query.get('factor') in ('population_density_km2','population_exposure39')
    ):
        primary=preferred_for(query['start'],query['end'])
        backup=fallback_for(query['start'],query['end'])
        # Both source identities are deterministic for this fixed release; a documented
        # unavailable source is never confused with a different research year.
        return METHOD,country_for(query.get('city')),primary,backup
    return None


@lru_cache(maxsize=96)
def _annual_available(dataset,country,year):
    import ee
    try:
        count=ee.ImageCollection(dataset).filter(ee.Filter.eq('country',country)).filter(ee.Filter.eq('year',year)).size().getInfo()
    except ee.EEException as exc:
        text=str(exc).lower()
        if ('not found' in text or 'does not exist' in text or 'permission denied' in text or 'does not have access' in text) and ('asset' in text or 'collection' in text):
            return False
        raise  # temporary transport/quota errors are never cached as scientific fallback
    if count not in (0,1):raise ValueError('人口年度集合存在重复影像，不能无依据地拼接')
    return count==1


def _annual_image(dataset,country,year):
    import ee
    return ee.Image(ee.ImageCollection(dataset).filter(ee.Filter.eq('country',country)).filter(ee.Filter.eq('year',year)).first()).select('population').rename('population_count')


@lru_cache(maxsize=96)
def _area_support(dataset,country,year,city_name,district):
    # Filtered population projection and the existing official city geometry;
    # no satellite observations or model training are repeated.
    import ee
    import city_boundary_api as city
    feature,_=city.city_boundary(city_name,district)
    scope=ee.Geometry(feature['geometry'])
    raw=_annual_image(dataset,country,year)
    raw=raw.updateMask(raw.gte(0))
    projection=ee.ImageCollection('MODIS/061/MOD11A1').first().select('LST_Day_1km').projection()
    support=raw.mask().unmask(0).setDefaultProjection(raw.projection()).reduceResolution(reducer=ee.Reducer.mean(),maxPixels=4096).reproject(projection).gte(.99)
    area=ee.Image.pixelArea()
    totals=area.rename('total').addBands(area.updateMask(support).rename('supported')).reduceRegion(reducer=ee.Reducer.sum(),geometry=scope,crs=projection,maxPixels=20000000,tileScale=4).getInfo()
    if not totals.get('total'):raise ValueError('研究区行政面积不可用，无法核验人口覆盖')
    return float(totals.get('supported') or 0)/float(totals['total'])


def load_population(query):
    import ee
    country=country_for(query.city)
    dataset,year=preferred_for(query.start,query.end)
    fallback_reason=None;annual_support=None
    if dataset!=GHSL:
        if not _annual_available(dataset,country,year):
            fallback_reason='WorldPop 当前固定发行版缺少该国家年份影像或无访问权限'
        else:
            annual_support=_area_support(dataset,country,year,query.city,query.district)
            if annual_support<MIN_WORLDPOP_AREA_SUPPORT:
                fallback_reason=f'WorldPop 完整人口覆盖网格仅占研究区面积 {100*annual_support:.1f}%，未达到城市人口背景选择的80%覆盖保护条件（每个网格仍须≥99%原始像元覆盖）'
        if fallback_reason:dataset,year=fallback_for(query.start,query.end)
    else:
        fallback_reason='研究年份超出WorldPop年度产品覆盖'
    if dataset==GHSL:
        raw=ee.Image(GHSL+'/'+str(year)).select('population_count')
        url='https://developers.google.com/earth-engine/datasets/catalog/JRC_GHSL_P2023A_GHS_POP'
    else:
        raw=_annual_image(dataset,country,year)
        url='https://developers.google.com/earth-engine/datasets/catalog/'+dataset.replace('/','_')
    raw=raw.updateMask(raw.gte(0))
    source={'id':'population_density_km2','title':provider(dataset)+' 人口背景','dataset':dataset,'year':year,'resolution_m':100,
            'data_nature':nature(year,dataset),'population_method_revision':METHOD,'country':country,
            'quality':'研究时段中点所对应的年度模型人口；缺测保留掩膜，人口密度按原像元面积换算；备用来源采用最近可用既往期次',
            'url':url}
    if annual_support is not None:source['worldpop_area_support']=annual_support
    if fallback_reason:source['fallback_reason']=fallback_reason
    return raw,source


def validate_population_source(source,start,end,city=None):
    actual=(source.get('dataset'),source.get('year'))
    primary=preferred_for(start,end)
    fallback=fallback_for(start,end)
    if actual!=primary and not (actual==fallback and source.get('fallback_reason')):
        return False
    support=source.get('worldpop_area_support')
    if actual[0]!=GHSL and support is None:return False
    if support is not None:
        if type(support) not in (float,int) or not 0<=support<=1.000001:return False
        if actual!=primary and support>=MIN_WORLDPOP_AREA_SUPPORT:return False
        if actual==primary and actual[0]!=GHSL and support<MIN_WORLDPOP_AREA_SUPPORT:return False
    return (source.get('data_nature')==nature(actual[1],actual[0]) and
            source.get('population_method_revision')==METHOD and source.get('country')==country_for(city))
