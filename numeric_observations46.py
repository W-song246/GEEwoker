"""Daily native-grid MODIS numbers; omit composite rendering and image sampling."""
import hashlib,json
from fastapi import HTTPException
import ee
import temperature_explorer_api as temperature
import city_boundary_api as city
from homepage_gee import BOUNDARY_REVISION

REVISION='native-daily-observations-v1'

def observations(query):
    city.validate_period(query)
    if query.metric!='temperature':
        raise HTTPException(422,'逐日预测取数接口仅支持白天地表温度。')
    feature,filename=city.city_boundary(query.city,query.district)
    area=ee.Geometry(feature['geometry'])
    projection=ee.ImageCollection(city.DATASET).first().select('LST_Day_1km').projection()
    collection=city.images(query.start,query.end,area)
    def attach(image):
        return image.set('forecast_daily46',temperature.native_reduce(image,area,projection)
                         .set('date',image.date().format('YYYY-MM-dd')))
    raw=ee.Dictionary({
        'total':temperature.native_reduce(ee.Image.constant(1).rename('LST_C'),area,projection),
        'daily':collection.map(attach).aggregate_array('forecast_daily46'),
        'image_count':collection.size(),
    }).getInfo()
    total=int((raw.get('total') or {}).get('LST_C_count') or 0)
    geometry_sha=hashlib.sha256(json.dumps(feature['geometry'],sort_keys=True,separators=(',',':'),ensure_ascii=False,allow_nan=False).encode()).hexdigest()
    return {**temperature.metadata(query,'observations'),
            'source_mode':'live','boundary_revision':BOUNDARY_REVISION,
            'boundary_code':str(feature['properties']['adcode']),
            'boundary_geometry_sha256':geometry_sha,'boundary_file':filename,
            'daily':city.daily_rows(query,raw.get('daily') or [],total),'total':total,
            'image_count':int(raw.get('image_count') or 0),
            'observations_revision':REVISION,
            'statistic':'Exact same native daily mean/min/max/count and QC as region; image rendering omitted'}
