"""One startup audit of three fixed public regions; GET reads its saved report only.

No arbitrary request can trigger GEE work. Native MOD13Q1 pixels and the current
strict production masks are measured unchanged; alternative masks are counts for
diagnosis only, never replacement observations or displayed NDVI values.
"""
import copy
import json
import os
import threading
from contextlib import asynccontextmanager
from datetime import date, timedelta
from pathlib import Path

REVISION = 'ndvi-native-mask-audit37-v1'
CASES = (('广州', None), ('深圳', '南山区'), ('合肥', None))


def audit_region(city_name, district):
    import ee
    import vegetation_explorer_api as vegetation
    from homepage_gee import canonical_feature
    from temperature_explorer_api import ExplorerQuery
    query = ExplorerQuery(city=city_name, district=district,
                          start=date(2025, 6, 1), end=date(2025, 6, 30), metric='ndvi')
    feature, _ = canonical_feature(query.city, query.district)
    area = ee.Geometry(feature['geometry'])
    projection = ee.ImageCollection(vegetation.DATASET).first().select('NDVI').projection()
    source = (ee.ImageCollection(vegetation.DATASET)
              .filterDate((query.start-timedelta(days=15)).isoformat(),
                          (query.end+timedelta(days=1)).isoformat()).filterBounds(area))
    start_ms = ee.Date(query.start.isoformat()).millis()
    end_ms = ee.Date((query.end+timedelta(days=1)).isoformat()).millis()

    def attach(raw):
        ndvi = raw.select('NDVI')
        doy = raw.select('DayOfYear')
        summary = raw.select('SummaryQA')
        land_type = raw.select('DetailedQA').rightShift(11).bitwiseAnd(7)
        land = land_type.eq(1)
        in_range = ndvi.gte(-2000).And(ndvi.lte(10000))
        year_start = ee.Date.fromYMD(raw.date().get('year'), 1, 1).millis()
        legacy_date = doy.subtract(1).multiply(86400000).add(year_start)
        double_date = doy.toDouble().subtract(1).multiply(86400000).add(year_start)
        legacy_inside = legacy_date.gte(start_ms).And(legacy_date.lt(end_ms)).And(doy.gte(1)).And(doy.lte(366))
        double_inside = double_date.gte(start_ms).And(double_date.lt(end_ms)).And(doy.gte(1)).And(doy.lte(366))
        # Independent June 2025 day-of-year check for the fixed audit period.
        doy_inside = doy.gte(152).And(doy.lte(181))
        strict = in_range.And(land).And(summary.eq(0))
        stages = {
            'source_pixels': ndvi.mask(), 'raw_range': in_range,
            'land_only': in_range.And(land),
            'date_legacy': in_range.And(legacy_inside),
            'date_double': in_range.And(double_inside),
            'date_doy': in_range.And(doy_inside),
            'summary_good': in_range.And(summary.eq(0)),
            'strict_before_date': strict,
            'strict_after_legacy_date': strict.And(legacy_inside),
            'strict_after_double_date': strict.And(double_inside),
            'strict_after_doy_date': strict.And(doy_inside),
            'marginal_count_only': in_range.And(land).And(summary.eq(1)).And(double_inside),
            'production_selected': vegetation.selected_observation(raw, query).mask(),
        }
        stage_image = ee.Image.cat([ee.Image.constant(1).rename(name).updateMask(mask)
                                    for name, mask in stages.items()])
        reduce = dict(geometry=area, crs=projection, maxPixels=1e9, tileScale=4)
        counts = stage_image.reduceRegion(reducer=ee.Reducer.count(), **reduce)
        qa_histogram = summary.updateMask(in_range.And(land).And(double_inside)).reduceRegion(
            reducer=ee.Reducer.frequencyHistogram(), **reduce)
        doy_stats = doy.updateMask(in_range.And(land)).reduceRegion(reducer=ee.Reducer.minMax(), **reduce)
        return raw.set('audit37', ee.Dictionary({
            'source_start': raw.date().format('YYYY-MM-dd'),
            'counts': counts, 'summary_qa_histogram_land_date': qa_histogram,
            'day_of_year_range_land': doy_stats,
        })).set('period_end_exclusive', vegetation.period_end(raw).millis())

    measured = source.map(attach).filter(ee.Filter.gt('period_end_exclusive', start_ms))
    result = ee.Dictionary({'source_image_count': measured.size(),
                            'images': measured.aggregate_array('audit37')}).getInfo()
    return {'city': city_name, 'district': district, 'start': query.start.isoformat(),
            'end': query.end.isoformat(), 'dataset': vegetation.DATASET,
            'boundary_code': str(feature['properties']['adcode']),
            'geometry_sha256': feature['properties']['geometry_sha256'],
            'counts_are_native_pixels': True, 'production_masks_changed': False,
            'alternative_masks_are_diagnostic_counts_only': True, **result}


class AuditRunner:
    def __init__(self, run_gee, ready, safe_error, *, compute=audit_region, root=None):
        self.run_gee, self.ready, self.safe_error, self.compute = run_gee, ready, safe_error, compute
        self.path = Path(root or os.getenv('MELON_HOME_CACHE_DIR', '/tmp/melon-home-cache'))/'ndvi-audit37.json'
        self.lock = threading.Lock()
        self.stop = threading.Event()
        self.thread = None
        self.report = {'revision': REVISION, 'status': 'waiting', 'results': [], 'errors': []}

    def snapshot(self):
        with self.lock:
            return copy.deepcopy(self.report)

    def save(self):
        self.path.parent.mkdir(parents=True, exist_ok=True)
        temp = self.path.with_suffix('.tmp')
        temp.write_text(json.dumps(self.snapshot(), ensure_ascii=False, allow_nan=False), encoding='utf-8')
        os.replace(temp, self.path)

    def start(self):
        if self.thread:
            return
        try:
            saved = json.loads(self.path.read_text(encoding='utf-8'))
            if saved.get('revision') == REVISION and saved.get('status') == 'ready' and len(saved.get('results', [])) == len(CASES):
                self.report = saved
                return
        except (OSError, ValueError):
            pass
        self.thread = threading.Thread(target=self.work, name='fixed-public-ndvi-audit37', daemon=True)
        self.thread.start()

    def work(self):
        from home_jobs import gee_priority
        for _ in range(240):
            if self.stop.is_set():
                return
            if self.ready() == 'ok':
                break
            if self.stop.wait(1):
                return
        else:
            with self.lock:
                self.report['status'] = 'waiting_for_gee'
            return
        with self.lock:
            self.report['status'] = 'running'
        for city_name, district in CASES:
            if self.stop.is_set():
                return
            try:
                with gee_priority(25):
                    row = self.run_gee(lambda: self.compute(city_name, district))
                with self.lock:
                    self.report['results'].append(row)
            except Exception as error:
                detail = getattr(error, 'detail', {})
                message = detail.get('message', '') if isinstance(detail, dict) else str(detail)
                with self.lock:
                    self.report['errors'].append({'city': city_name, 'district': district,
                                                  'error_type': type(error).__name__,
                                                  'message': self.safe_error(message or error)})
            self.save()
        with self.lock:
            self.report['status'] = 'incomplete' if self.report['errors'] else 'ready'
        self.save()


def register_ndvi_audit(app, run_gee, ready, safe_error):
    runner = AuditRunner(run_gee, ready, safe_error)
    app.state.ndvi_audit37 = runner

    @app.get('/research2/diagnostics/ndvi37', include_in_schema=False)
    def report():
        return runner.snapshot()

    old_lifespan = app.router.lifespan_context

    @asynccontextmanager
    async def lifespan(application):
        async with old_lifespan(application):
            runner.start()
            try:
                yield
            finally:
                runner.stop.set()

    app.router.lifespan_context = lifespan

