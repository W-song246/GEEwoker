"""Short HTTP responses and serialized background GEE jobs; no synthetic data.

Only public national cached snapshots are readable without the private Worker token.
All arbitrary computations remain behind the original authentication dependency.
"""
import itertools, json, logging, os, queue, threading, time, hashlib, copy, gc
from contextlib import contextmanager
from pathlib import Path
from homepage_gee import SCHEMA, PRODUCTS, cached_calculate, worker_cache_path, full_month, national_history_plan, BOUNDARY_REVISION, query_overview_statistics, register_immutable_boundary35
_priority = threading.local()
_restricted_quota = False

@contextmanager
def gee_priority(value):
    previous = getattr(_priority, 'value', 0)
    _priority.value = value
    try:
        yield
    finally:
        _priority.value = previous

class GeeGate:
    """Bounded GEE computations, FIFO within priority, no busy-lock 429.

    Interactive regional queries precede home imagery, yearly statistics and
    startup checks. Running GEE calls finish normally; no cancellation can make
    us release a slot while Google's calculation is still executing.
    """

    def __init__(self, capacity=None):
        self.condition = threading.Condition()
        self.waiting = []
        self.counter = itertools.count()
        self.owners = {}
        self.capacity = max(1, min(4, capacity or int(os.getenv('MELON_GEE_CONCURRENCY', '4'))))

    def acquire(self, blocking=True, timeout=-1):
        token = (getattr(_priority, 'value', 0), next(self.counter))

        def rank(item):
            return (item[0]() if callable(item[0]) else item[0], item[1])
        deadline = time.monotonic() + timeout if timeout >= 0 else float('inf')
        with self.condition:
            self.waiting.append(token)
            try:
                while len(self.owners) >= (1 if _restricted_quota else self.capacity) or token != min(self.waiting, key=rank) or (rank(token)[0] >= 10 and any((p >= 10 for p in self.owners.values()))):
                    remaining = deadline - time.monotonic()
                    if not blocking or remaining <= 0:
                        return False
                    self.condition.wait(min(remaining, 0.2 if callable(token[0]) else 30))
                self.owners[threading.get_ident()] = rank(token)[0]
                return True
            finally:
                self.waiting.remove(token)
                self.condition.notify_all()

    def release(self):
        with self.condition:
            self.owners.pop(threading.get_ident(), None)
            self.condition.notify_all()

    def health(self):
        with self.condition:
            return {'active': bool(self.owners), 'active_requests': len(self.owners), 'capacity': 1 if _restricted_quota else self.capacity, 'restricted_quota': _restricted_quota, 'background_limit': 1, 'waiting': len(self.waiting), 'priorities': sorted((t[0]() if callable(t[0]) else t[0] for t in self.waiting))}

class QueryJobs:
    """Private, persistent, content-addressed jobs for existing explorer science."""

    def __init__(self, run_gee, download_map, compute=None):
        self.run_gee, self.download_map = (run_gee, download_map)
        self.compute = compute or self.calculate
        self.lock = threading.RLock()
        self.entries = {}
        self.queue = queue.Queue(64)
        self.supplement_queue = queue.PriorityQueue(64)
        self.supplement_order = itertools.count()
        self.atlas_queue = queue.Queue(2)
        self.thread = None
        self.active = set()
        self.stop = threading.Event()
        self.last_interactive = 0
        self.auto_prepare = None
        self.history96 = {}
        self.root = Path(os.getenv('MELON_QUERY_CACHE_DIR', '/tmp/melon-query-cache'))
        self.root.mkdir(parents=True, exist_ok=True)

    def calculate(self, operation, query):
        from temperature_explorer_api import cached
        if operation == 'national_heat97':
            import atlas_year97
            result = atlas_year97.job(query, run_gee=self.run_gee)
        elif operation == 'national_heat89':
            import atlas_year97
            result = atlas_year97.month_job(query, run_gee=self.run_gee)
        elif operation == 'national_heat67':
            import national_heat67
            result = national_heat67.job(query, run_gee=self.run_gee, render=True)
        elif operation in ('heat50_factors63', 'heat50_layer63', 'heat50_point27'):
            import research_worker63
            result = self.run_gee(lambda: getattr(research_worker63, operation)(query, self.download_map))
        elif operation == 'heat50_statistics':
            import research_worker63
            result = self.run_gee(lambda: research_worker63._statistics63(query))
        elif operation.startswith('heat50_') or operation == 'thermal_factors50':
            import numeric_observations46 as numeric
            result = self.run_gee(lambda: numeric.heat50_image(query, self.download_map) if operation == 'heat50_image' else getattr(numeric, operation)(query))
        elif operation == 'heat_island':
            from numeric_observations46 import heat_island49
            result = self.run_gee(lambda: heat_island49(query, self.download_map))
        elif operation == 'observations':
            from numeric_observations46 import observations
            result = self.run_gee(lambda: observations(query))
        else:
            result = self.run_gee(lambda: query_overview_statistics(query)) if operation == 'overview' else cached(query, operation, self.run_gee, self.download_map)
        result['boundary_revision'] = BOUNDARY_REVISION
        result['boundary_code'] = str(result.get('boundary_code') or result.get('feature', {}).get('properties', {}).get('adcode', ''))
        return result

    @staticmethod
    def identity(operation, query):
        raw = query.model_dump(mode='json') if hasattr(query, 'model_dump') else query
        from population_policy44 import cache_tag
        population_key=cache_tag(operation,raw)
        return hashlib.sha256(json.dumps(['explorer-jobs-v2', BOUNDARY_REVISION, 'approved-reference-20261130', operation, raw] + (['heat-research63-layer-v10-science27'] if operation == 'heat50_layer63' else ['heat-research63-factors-v5-area27'] if operation == 'heat50_factors63' else ['factor-grid50-v2'] if operation == 'thermal_factors50' else ['thermal-workbench50-v2'] if operation.startswith('heat50_') else []) + (['heat49-planar-v3'] if operation == 'heat_island' else []) + (['overview-night-v3-district'] if operation == 'overview' else []) + (['thermal-quality40-v1'] if operation in ('heat50_statistics', 'heat50_image', 'heat50_factors63', 'heat50_point27') or (operation == 'heat50_layer63' and raw.get('factor') in ('suhi_c','lst_c','uhi_frequency27','population_exposure39')) else []) + ([population_key] if population_key else []), sort_keys=True).encode()).hexdigest()

    def read(self, key):
        try:
            saved = json.loads((self.root / (key + '.json')).read_text(encoding='utf-8'))
            if saved['expires'] > time.time():
                return saved['data']
        except (ValueError, KeyError, OSError):
            pass

    def status(self, key):
        saved = self.read(key)
        if saved is not None:
            return {'status': 'ready', 'job_id': key, 'cache_hit': True, 'result': saved}
        with self.lock:
            entry = self.entries.get(key)
            if entry and entry.get('status') == 'ready':
                self.entries.pop(key, None)
                entry = None
            return copy.deepcopy(entry) if entry else None

    def submit(self, operation, query):
        if self.auto_prepare:
            self.auto_prepare()
        key = self.identity(operation, query)
        with self.lock:
            entry = self.status(key)
            if entry and (entry['status'] != 'failed' or entry.get('retry_at', 0) > time.time()):
                return entry
            if self.queue.qsize() + self.supplement_queue.qsize() + self.atlas_queue.qsize() >= 64:
                return {'status': 'busy', 'retry_after': 2}
            if operation in ('national_heat67', 'national_heat89', 'national_heat97') and self.atlas_queue.full():
                return {'status': 'busy', 'retry_after': 2}
            if operation not in ('national_heat67', 'national_heat89', 'national_heat97'):
                self.last_interactive = time.monotonic()
            self.entries[key] = {'status': 'queued', 'job_id': key, 'retry_after': 0.6, 'queued_at': time.monotonic()}
            work_queue = self.atlas_queue if operation in ('national_heat67', 'national_heat89', 'national_heat97') else self.supplement_queue if operation in ('relationship', 'overview', 'heat_island', 'heat50_geometry', 'heat50_statistics', 'heat50_image', 'thermal_factors50', 'heat50_factors63', 'heat50_layer63') else self.queue
            if work_queue is self.supplement_queue:
                rank = 0 if operation in ('heat50_geometry', 'heat50_statistics') else 1 if operation == 'heat50_image' or (operation == 'heat50_layer63' and getattr(query, 'factor', 'suhi_c') == 'suhi_c') else 2 if operation in ('heat50_factors63', 'thermal_factors50') else 3
                work_queue.put_nowait((rank, next(self.supplement_order), key, operation, query))
            else:
                work_queue.put_nowait((key, operation, query))
            if not self.thread or not self.thread.is_alive():
                threads = [threading.Thread(target=self.work, args=(self.queue,), name='interactive-gee-jobs-' + str(i), daemon=True) for i in range(2)]
                threads.extend((threading.Thread(target=self.work, args=(self.supplement_queue,), name='supplement-gee-jobs-' + str(i), daemon=True) for i in range(4)))
                threads.append(threading.Thread(target=self.work, args=(self.atlas_queue,), name='requested-atlas-jobs', daemon=True))
                self.thread = threads[0]
                for thread in threads:
                    thread.start()
            return self.entries[key].copy()

    def work(self, work_queue=None):
        global _restricted_quota
        work_queue = work_queue or self.queue
        while not self.stop.is_set():
            try:
                item = work_queue.get(timeout=0.5)
                key, operation, query = item[-3:]
            except queue.Empty:
                continue
            with self.lock:
                self.active.add(key)
            began = time.monotonic()
            queued_at = self.entries.get(key, {}).get('queued_at', began)
            try:
                with self.lock:
                    self.entries[key] = {'status': 'running', 'job_id': key, 'retry_after': 0.6}
                for attempt in range(3):
                    try:
                        with gee_priority(10 if operation in ('national_heat67', 'national_heat89', 'national_heat97') else 3 if operation == 'overview' else 4 if operation in ('relationship', 'heat_island', 'heat50_geometry', 'heat50_statistics', 'heat50_image', 'thermal_factors50', 'heat50_factors63', 'heat50_layer63') else 0):
                            result = self.compute(operation, query)
                        break
                    except Exception as error:
                        detail = getattr(error, 'detail', {})
                        reason = str(detail.get('message', '') if isinstance(detail, dict) else detail).lower()
                        if 'restricted mode' in reason:
                            _restricted_quota = True
                        retryable = getattr(error, 'status_code', 0) in (429, 503) or any((s in reason for s in ('429', 'too many concurrent', 'too many requests', 'concurrency limit', 'restricted mode', 'temporarily', '503', 'timed out', 'timeout', 'connection reset', 'deadline exceeded', 'internal error', '内部暂时错误', '流量保护服务暂不可用')))
                        if not retryable or attempt == 2:
                            raise
                        with self.lock:
                            self.entries[key] = {'status': 'retrying', 'job_id': key, 'retry_after': 1}
                        if self.stop.wait(2 * (attempt + 1)):
                            raise RuntimeError('Worker stopping')
                lifetime = 6 * 3600
                try:
                    from datetime import date
                    raw = query.model_dump(mode='json') if hasattr(query, 'model_dump') else query
                    if (date.today() - date.fromisoformat(raw['end'])).days > 62:
                        lifetime = 30 * 86400
                except (KeyError, ValueError, TypeError):
                    pass
                path = self.root / (key + '.json')
                temp = path.with_suffix('.tmp')
                temp.write_text(json.dumps({'expires': time.time() + lifetime, 'data': result}, allow_nan=False), encoding='utf-8')
                os.replace(temp, path)
                elapsed = round(time.monotonic() - began, 3)
                with self.lock:
                    self.entries[key] = {'status': 'ready', 'job_id': key, 'compute_seconds': elapsed, 'queue_seconds': round(began-queued_at,3), 'cache_hit': False, 'expires': time.time() + lifetime}
                del result
                logging.getLogger('uvicorn.error').info('GEE interactive %s ready in %.3fs', operation, elapsed)
            except Exception as error:
                detail = getattr(error, 'detail', None)
                message = detail if isinstance(detail, str) and getattr(error, 'status_code', None) == 422 else '真实 GEE 计算未完成：' + str(detail.get('message', ''))[:300] if isinstance(detail, dict) and detail.get('message') else '真实 GEE 计算未完成，请稍后重试。'
                with self.lock:
                    self.entries[key] = {'status': 'failed', 'job_id': key, 'message': message, 'error_type': type(error).__name__, 'retry_at': time.time() + 5}
                logging.getLogger('uvicorn.error').warning('GEE interactive %s failed: %s', operation, type(error).__name__)
            finally:
                with self.lock:
                    self.active.discard(key)
                work_queue.task_done()
                with self.lock:
                    if len(self.entries) > 128:
                        for old in list(self.entries):
                            if len(self.entries) <= 96:
                                break
                            if self.entries[old]['status'] in ('ready', 'failed'):
                                self.entries.pop(old)
                gc.collect()

    def is_busy(self):
        with self.lock:
            return bool(self.active or self.queue.qsize() or self.supplement_queue.qsize() or (time.monotonic() - self.last_interactive < 10))

    def health(self):
        from ee_transport98 import health
        transport = health()
        with self.lock:
            return {'revision': 6, 'research_workbench_api': 'heat-research88-v1', 'population_background_api': __import__('population_policy44').METHOD, 'supplement_scheduler': 'priority-four-readers32-overlap', 'supplement_readers': 4, 'national_statistics_api': 'province-statistics89', 'national_year_api': 'shared-terrain-year97', 'national_month_api': 'shared-year97', 'request_transport': transport, 'owned_atlas_history': copy.deepcopy(self.history96), 'recent_error_types': [e.get('error_type') for e in list(self.entries.values()) if e.get('status') == 'failed'][-3:], 'completed_payload_storage': 'disk', 'metadata_limit': 128, 'thermal_workbench_api': 'thermal-workbench50-v1', 'observations_api': 'native-daily-observations-v1', 'heat_island_api': 'ghsl-centre-rural-equal-area-terrain-native-v3', 'active': bool(self.active), 'active_queries': len(self.active), 'queued': self.queue.qsize() + self.supplement_queue.qsize() + self.atlas_queue.qsize(), 'primary_queued': self.queue.qsize(), 'supplement_queued': self.supplement_queue.qsize(), 'atlas_queued': self.atlas_queue.qsize(), 'atlas_durable_intermediates': True, 'atlas_raster_revision': 'national-local-rural-reference82-v1', 'persistent': True}

def register_query_jobs(app, check_token, run_gee, download_map):
    from fastapi import Depends, HTTPException
    from temperature_explorer_api import ExplorerQuery, PointQuery, RelationshipQuery, city
    from pydantic import ValidationError, Field
    from typing import Literal

    class HeatQuery50(ExplorerQuery):
        reference: Literal['matched', 'ring'] = 'matched'
        thermal_period: Literal['day', 'night'] = 'day'

    class ResearchQuery63(HeatQuery50):
        factor: str = 'suhi_c'
        display: Literal['local', 'fixed', 'classified', 'grades'] = 'local'
        product: Literal['modis', 'landsat'] = 'modis'
        frequency_threshold27: float = Field(default=1.0, ge=-8, le=20)
        minimum_observations27: int = Field(default=3, ge=3, le=366)
        point_longitude27: float = Field(default=0, ge=-180, le=180)
        point_latitude27: float = Field(default=0, ge=-90, le=90)

    class NationalYearQuery97(ExplorerQuery):
        atlas_months: list[int] = Field(min_length=1, max_length=12)
    service = QueryJobs(run_gee, download_map)
    app.state.query_jobs = service
    owned_range = os.getenv('RENDER_SERVICE_ID') == 'srv-dcgcbdugekts73eh2qs0'
    history_started = threading.Event()
    service.history96 = {'enabled': owned_range, 'visible_years': list(range(2020, 2027)), 'baseline_year': 2019, 'status': 'idle', 'year': None, 'completed_years': []}

    def prepare_owned_history96():
        from datetime import date
        import calendar
        for year in (2020, 2019, 2026, 2025, 2024, 2023, 2022, 2021):
            months = [month for month in range(1, 13) if date(year, month, calendar.monthrange(year, month)[1]) < date.today()]
            if not months:
                continue
            query = NationalYearQuery97(city='中国', district=None, metric='temperature', start=date(year, 1, 1), end=date(year, months[-1], calendar.monthrange(year, months[-1])[1]), atlas_months=months)
            with service.lock:
                service.history96.update(status='preparing', year=year, error_type=None)
            while not service.stop.is_set():
                entry = service.submit('national_heat97', query)
                if entry.get('status') == 'busy':
                    service.stop.wait(10)
                    continue
                key = entry.get('job_id')
                while key and entry and (entry.get('status') not in ('ready', 'failed')) and (not service.stop.is_set()):
                    service.stop.wait(8)
                    entry = service.status(key)
                if service.stop.is_set():
                    return
                if entry and entry.get('status') == 'ready':
                    result = entry.get('result') or service.read(key)
                    if result and result.get('source_mode') == 'live' and (result.get('year') == year) and (result.get('months') == months) and all((result.get('units_per_month', {}).get(str(month)) == 375 for month in months)):
                        with service.lock:
                            service.history96['completed_years'].append(year)
                        logging.getLogger('uvicorn.error').info('National year %s verified and saved', year)
                        break
                with service.lock:
                    service.history96.update(status='retrying', error_type=(entry or {}).get('error_type', 'result_not_ready'))
                service.stop.wait(60)
                with service.lock:
                    service.history96.update(status='preparing')
        with service.lock:
            service.history96.update(status='complete', year=None, error_type=None)

    def launch_owned_history96():
        if not owned_range:
            return
        with service.lock:
            if history_started.is_set():
                return
            history_started.set()
        threading.Thread(target=prepare_owned_history96, name='owner-requested-seven-year-atlas', daemon=True).start()
    service.auto_prepare = launch_owned_history96
    from contextlib import asynccontextmanager
    previous_lifespan = app.router.lifespan_context

    @asynccontextmanager
    async def requested_history_lifespan(application):
        async with previous_lifespan(application) as state:
            launch_owned_history96()
            try:
                yield state
            finally:
                service.stop.set()
    app.router.lifespan_context = requested_history_lifespan

    @app.post('/research2/heat50/references', dependencies=[Depends(check_token)])
    def restore_reference50(body: dict):
        from numeric_observations46 import heat50_restore_reference
        try:
            query = HeatQuery50.model_validate(body.get('query', {}))
        except ValidationError:
            raise HTTPException(422, 'Invalid query parameters') from None
        return heat50_restore_reference(query, body.get('reference', {}))

    @app.post('/research2/explorer/jobs/{operation}', dependencies=[Depends(check_token)])
    def submit(operation: str, body: dict):
        models = {'national_heat97': NationalYearQuery97, 'national_heat89': ExplorerQuery, 'national_heat67': ExplorerQuery, 'heat50_factors63': ResearchQuery63, 'heat50_layer63': ResearchQuery63, 'heat50_point27': ResearchQuery63, 'heat50_geometry': HeatQuery50, 'heat50_statistics': HeatQuery50, 'heat50_image': HeatQuery50, 'thermal_factors50': HeatQuery50, 'overview': ExplorerQuery, 'region': ExplorerQuery, 'observations': ExplorerQuery, 'heat_island': ExplorerQuery, 'point': PointQuery, 'history': ExplorerQuery, 'relationship': RelationshipQuery}
        if operation not in models:
            raise HTTPException(404, 'Unknown operation')
        try:
            query = models[operation].model_validate(body)
        except ValidationError:
            raise HTTPException(422, 'Invalid query parameters') from None
        city.validate_period(query)
        if operation in ('observations', 'heat_island', 'heat50_geometry', 'heat50_statistics', 'heat50_image', 'thermal_factors50', 'heat50_factors63', 'heat50_layer63') and query.metric != 'temperature':
            raise HTTPException(422, '逐日预测取数接口仅支持白天地表温度。')
        if operation == 'relationship' and (query.longitude is None) != (query.latitude is None):
            raise HTTPException(422, '经纬度需要同时提供。')
        return service.submit(operation, query)

    @app.get('/research2/explorer/jobs/{key}', dependencies=[Depends(check_token)])
    def status(key: str):
        import re
        if not re.fullmatch('[0-9a-f]{64}', key):
            raise HTTPException(404)
        result = service.status(key)
        if result is None:
            raise HTTPException(404, 'Job is not cached; resubmit the same query')
        return result

class HomeYield35(Exception):
    pass

class HomeJobs:

    def __init__(self, run_gee, download_map, foreground_busy=None):
        self.run_gee, self.download_map = (run_gee, download_map)
        self.lock = threading.RLock()
        self.entries = {}
        self.foreground_busy = foreground_busy or (lambda: False)
        self.selection_counter = itertools.count(1)
        self.latest_selection = {}
        self.queues = {name: queue.PriorityQueue() for name in ('interactive', 'maintenance')}
        self.queue = self.queues['interactive']
        self.counter = itertools.count()
        self.stop = threading.Event()
        self.thread = None
        self.threads = []
        self.running = set()
        self.local = threading.local()
        self.active_jobs = {}
        self.history = {'running': False, 'ready_jobs': 0, 'total_jobs': 0, 'active': None}
        self.ready_periods = {}
        self._national_boundary = None
        self.active = None
        self.started_at = None
        self.phase = 'idle'
        self.chunks = 0
        self.boundary_path = Path(__file__).resolve().parent / 'home_national_boundaries.json'

    def national(self, operation, year, month, metric):
        if self._national_boundary is None:
            self._national_boundary = register_immutable_boundary35(json.loads(self.boundary_path.read_text(encoding='utf-8')))
        return dict(operation=operation, year=year, month=7 if operation == 'annual' else month, metric='temperature' if operation != 'map' else metric, code='100000', boundary=self._national_boundary)

    def remember_ready(self, payload, data):
        if payload.get('code') != '100000' or payload.get('boundary') is not self._national_boundary or data.get('source_mode') != 'live' or (data.get('status', 'ready') != 'ready'):
            return
        record = {k: payload[k] for k in ('operation', 'year', 'month', 'metric')}
        record['generated_at'] = data.get('gee_generated_at')
        identity = '|'.join((str(record[k]) for k in ('operation', 'year', 'month', 'metric')))
        with self.lock:
            self.ready_periods[identity] = record

    def manifest(self):
        with self.lock:
            periods = list(self.ready_periods.values())
        return {'schema': SCHEMA, 'periods': periods, 'count': len(periods), 'source_mode': 'live', 'boundary_revision': BOUNDARY_REVISION}

    @staticmethod
    def read(payload):
        path = worker_cache_path(payload)
        try:
            saved = json.loads(path.read_text(encoding='utf-8'))
            if saved['expires'] > time.time():
                return saved['data']
        except (OSError, ValueError, KeyError):
            pass

    def snapshot(self, operation, year, month, metric):
        payload = self.national(operation, year, month, metric)
        data = self.read(payload)
        if data:
            return data
        with self.lock:
            entry = self.entries.get(str(worker_cache_path(payload)))
        if entry:
            return entry.copy()
        return {'status': 'not_precomputed', 'schema': SCHEMA, 'message': '该年月尚未预计算。'}

    def get(self, payload, priority=None):
        automatic = priority is None
        priority = priority if priority is not None else 20 if payload['operation'] == 'annual' else 5
        if payload['operation'] != 'annual' and (not full_month(payload['year'], payload['month'])):
            return {'status': 'unavailable', 'message': '该月份没有完整数据。'}
        saved = self.read(payload)
        if saved:
            self.remember_ready(payload, saved)
            return saved
        key = str(worker_cache_path(payload))
        with self.lock:
            if automatic and payload['operation'] != 'annual':
                group = payload['operation']
                selected = self.latest_selection.get(group)
                if selected and selected[0] == key:
                    priority = selected[1]
                else:
                    priority = (1 if group == 'map' else 3) + 1 / next(self.selection_counter)
                    self.latest_selection[group] = (key, priority)
            previous = self.entries.get(key)
            if previous and (previous['status'] in ('loading', 'partial') or previous.get('retry_at', 0) > time.time()):
                if priority < previous.get('priority', priority):
                    previous['priority'] = priority
                    if key not in self.running:
                        self.target_queue(payload, priority).put((priority, next(self.counter), key, payload))
                return previous.copy()
            if sum((q.qsize() for q in self.queues.values())) >= 64:
                return {'status': 'busy', 'retry_after': 3}
            self.entries[key] = {'status': 'loading', 'retry_after': 1, 'schema': SCHEMA, 'priority': priority}
            self.target_queue(payload, priority).put((priority, next(self.counter), key, payload))
            if not self.thread or not self.thread.is_alive():
                self.threads = [threading.Thread(target=self.work, args=(q,), name='home-gee-' + name, daemon=True) for name, q in self.queues.items()]
                self.thread = self.threads[0]
                for thread in self.threads:
                    thread.start()
            return self.entries[key].copy()

    def slot(self, operation):
        attempt = 0
        while attempt < 150:
            if self.stop.is_set():
                raise RuntimeError('Worker stopping')
            try:
                key = getattr(self.local, 'key', '')
                with self.lock:
                    priority = self.entries.get(key, {}).get('priority', getattr(self.local, 'priority', 10))
                queue_for_job = self.target_queue({'operation': 'annual'}, priority)
                with queue_for_job.mutex:
                    next_priority = queue_for_job.queue[0][0] if queue_for_job.queue else priority
                if next_priority < priority:
                    raise HomeYield35()
                if self.foreground_busy():
                    self.phase = 'yielding_to_query'
                    if self.stop.wait(0.25):
                        raise RuntimeError('Worker stopping')
                    continue
                self.phase = 'waiting_for_gee'

                def execute():
                    self.phase = 'gee_request'
                    result = operation()
                    self.chunks += 1
                    self.phase = 'between_requests'
                    return result
                job_key = getattr(self.local, 'key', '')
                default_priority = getattr(self.local, 'priority', 10)

                def live_priority():
                    with self.lock:
                        return self.entries.get(job_key, {}).get('priority', default_priority)
                with gee_priority(live_priority):
                    return self.run_gee(execute)
            except Exception as error:
                if getattr(error, 'status_code', None) != 429:
                    raise
                attempt += 1
                self.stop.wait(2)
        raise RuntimeError('GEE remained busy')

    def target_queue(self, payload, priority):
        return self.queues['maintenance' if priority >= 10 else 'interactive']

    def work(self, work_queue=None):
        work_queue = work_queue or self.queue
        while not self.stop.is_set():
            try:
                priority, _, key, payload = work_queue.get(timeout=1)
            except queue.Empty:
                continue
            with self.lock:
                entry = self.entries.get(key, {})
                if key in self.running or entry.get('status') not in ('loading', 'partial') or entry.get('priority', priority) < priority:
                    work_queue.task_done()
                    continue
                self.running.add(key)
                self.active_jobs[key] = {'operation': payload['operation'], 'year': payload['year'], 'month': payload['month'], 'metric': payload['metric'], 'priority': priority, 'started_at': time.time()}
            self.local.priority = priority
            self.local.key = key
            began = time.monotonic()
            self.active = {k: payload[k] for k in ('operation', 'year', 'month', 'metric')}
            self.started_at = time.time()
            self.chunks = 0
            try:
                self.slot(lambda: None)

                def progress(data):
                    with self.lock:
                        self.entries[key] = {**data, 'retry_after': 2, 'priority': min(priority, self.entries.get(key, {}).get('priority', priority))}
                result = cached_calculate(payload, self.download_map, self.slot, progress)
                result.setdefault('status', 'ready')
                result['compute_seconds'] = round(time.monotonic() - began, 3)
                with self.lock:
                    self.entries[key] = {'status': 'ready', 'schema': SCHEMA, 'compute_seconds': result['compute_seconds']}
                self.remember_ready(payload, result)
                del result
                logging.getLogger('uvicorn.error').info('National %s %s-%s %s ready in %.2fs', payload['operation'], payload['year'], payload['month'], payload['metric'], time.monotonic() - began)
            except HomeYield35:
                with self.lock:
                    priority = self.entries.get(key, {}).get('priority', priority)
                self.target_queue(payload, priority).put((priority, next(self.counter), key, payload))
            except Exception as error:
                detail = getattr(error, 'detail', {})
                reason = detail.get('message', '') if isinstance(detail, dict) else ''
                logging.getLogger('uvicorn.error').error('National %s failed (%s): %s', payload['operation'], type(error).__name__, reason)
                with self.lock:
                    self.entries[key] = {'status': 'unavailable', 'schema': SCHEMA, 'retry_at': time.time() + 30, 'message': '真实 GEE 计算未完成，正在自动重试。', 'retryable': True, 'error_type': detail.get('error_type', type(error).__name__) if isinstance(detail, dict) else type(error).__name__, 'reason': reason[:350]}
            finally:
                with self.lock:
                    self.running.discard(key)
                    self.active_jobs.pop(key, None)
                self.active = None
                self.phase = 'idle'
                work_queue.task_done()

    def health(self):
        return {'revision': 8, 'ready_periods': len(self.ready_periods), 'history_precompute': self.history.copy(), 'active_jobs': list(self.active_jobs.values()), 'active': self.active, 'elapsed_seconds': round(time.time() - self.started_at, 1) if self.active else 0, 'phase': self.phase, 'completed_requests': self.chunks, 'queued': sum((q.qsize() for q in self.queues.values())), 'lanes': {n: q.qsize() for n, q in self.queues.items()}, 'thread_alive': bool(self.thread and self.thread.is_alive())}

    def start_default(self):
        if os.getenv('MELON_HOME_PRECOMPUTE', '0') == '0' or not self.boundary_path.is_file():
            return
        for operation, metric in [('map', 'temperature'), ('map', 'ndvi'), ('monthly', 'temperature')]:
            self.get(self.national(operation, 2025, 7, metric), priority=30)
        if os.getenv('MELON_HOME_WARM_HISTORY', '0') != '0':
            threading.Thread(target=self.precompute_history, name='national-history-2015-2026', daemon=True).start()

    def precompute_history(self):
        while not self.stop.is_set():
            defaults = [self.snapshot(op, 2025, 7, metric) for op, metric in [('map', 'temperature'), ('map', 'ndvi'), ('monthly', 'temperature')]]
            if all((d.get('status', 'ready') == 'ready' for d in defaults)):
                break
            if self.stop.wait(10):
                return
        plan = list(national_history_plan())
        with self.lock:
            self.history.update(running=True, total_jobs=len(plan), start_year=2015, end_year=2026, missing_jobs=0)
        for operation, year, month, metric in plan:
            if self.stop.is_set():
                return
            task = dict(operation=operation, year=year, month=month, metric=metric)
            with self.lock:
                self.history['active'] = task
            payload = self.national(operation, year, month, metric)
            deadline = time.monotonic() + 1200
            while not self.stop.is_set() and time.monotonic() < deadline:
                data = self.get(payload, priority=40)
                if data.get('status', 'ready') == 'ready':
                    with self.lock:
                        self.history['ready_jobs'] += 1
                    break
                if data.get('status') == 'unavailable':
                    with self.lock:
                        self.history['missing_jobs'] += 1
                    break
                if self.stop.wait(2):
                    return
        with self.lock:
            self.history.update(running=False, active=None)

def register_street_tiles(app, check_token):
    register_place_search49(app, check_token)
    'Authenticated fixed OSM relay; independent of all GEE computation lanes.'
    import secrets
    import requests
    from fastapi import Depends, HTTPException, Request
    from fastapi.responses import Response
    root = Path(os.getenv('MELON_ROAD_CACHE_DIR', '/tmp/melon-road-tiles'))
    root.mkdir(parents=True, exist_ok=True)
    slots = threading.BoundedSemaphore(6)
    road_local = threading.local()

    def road_http():
        if not hasattr(road_local, 'http'):
            road_local.http = requests.Session()
        return road_local.http
    locks = [threading.Lock() for _ in range(64)]
    png = b'\x89PNG\r\n\x1a\n'

    @app.get('/research2/basemap/{z}/{x}/{y}.png', dependencies=[Depends(check_token)])
    def street_tile(z: int, x: int, y: int, request: Request):
        if not 0 <= z <= 19 or not 0 <= x < 2 ** z or (not 0 <= y < 2 ** z):
            raise HTTPException(404, 'Tile not found')
        name = f'{z}-{x}-{y}.png'
        path = root / name
        with locks[hash(name) % len(locks)]:
            try:
                raw = path.read_bytes() if path.is_file() else None
                if raw and raw.startswith(png) and (time.time() - path.stat().st_mtime < 604800):
                    return Response(raw, media_type='image/png', headers={'Cache-Control': 'private, max-age=604800', 'X-Basemap-Cache': 'hit'})
            except OSError:
                raw = None
            if not slots.acquire(timeout=3):
                raise HTTPException(503, 'Road tiles busy')
            try:
                headers = {'User-Agent': 'MELON-EcoResearch/eco29 (+https://github.com/W-song246/GEEwoker)', 'Referer': 'http://43.142.162.48:7862/'}
                response = road_http().get(f'https://tile.openstreetmap.org/{z}/{x}/{y}.png', headers=headers, timeout=(2, 5))
                response.raise_for_status()
                body = response.content
                if not body.startswith(png) or len(body) > 1048576:
                    raise ValueError('Invalid road tile')
                files = list(root.glob('*.png'))
                if len(files) < 1024 and sum((p.stat().st_size for p in files)) + len(body) <= 67108864:
                    tmp = root / (name + '.' + secrets.token_hex(5) + '.tmp')
                    try:
                        tmp.write_bytes(body)
                        os.replace(tmp, path)
                    finally:
                        tmp.unlink(missing_ok=True)
                return Response(body, media_type='image/png', headers={'Cache-Control': 'private, max-age=604800', 'X-Basemap-Route': 'osm-relay'})
            except (requests.RequestException, ValueError):
                if raw and raw.startswith(png):
                    return Response(raw, media_type='image/png', headers={'Cache-Control': 'private, max-age=300', 'X-Basemap-Cache': 'stale'})
                raise HTTPException(502, 'Road tile upstream unavailable') from None
            finally:
                slots.release()

def register_place_search49(app, check_token):
    """Authenticated Photon relay, independent of the GEE queue."""
    import requests
    from fastapi import Depends, HTTPException, Query
    from pathlib import Path
    root = Path('/tmp/melon-photon49')
    root.mkdir(parents=True, exist_ok=True)
    lock = threading.Lock()
    last = [0.0]

    @app.get('/research2/places/search', dependencies=[Depends(check_token)])
    def place(q: str=Query(min_length=2, max_length=90), lat: float=Query(ge=-85, le=85), lon: float=Query(ge=-180, le=180)):
        key = hashlib.sha256(json.dumps([q, round(lat, 2), round(lon, 2)], ensure_ascii=False).encode()).hexdigest()
        path = root / (key + '.json')
        with lock:
            try:
                saved = json.loads(path.read_text())
                if saved['expires'] > time.time():
                    return saved['data']
            except (OSError, ValueError, KeyError):
                pass
            if time.monotonic() - last[0] < 1:
                raise HTTPException(429, '地点搜索较频繁，请稍后再试。')
            last[0] = time.monotonic()
            try:
                r = requests.get(os.getenv('MELON_PHOTON_URL', 'https://photon.komoot.io/api/'), params={'q': q, 'lat': lat, 'lon': lon, 'limit': 8}, headers={'User-Agent': 'MELON-EcoResearch (+https://github.com/W-song246/GEEwoker)'}, timeout=(3, 8))
                r.raise_for_status()
                if len(r.content) > 512000:
                    raise ValueError('Place response too large')
                data = r.json()
                if not isinstance(data, dict) or not isinstance(data.get('features'), list):
                    raise ValueError('Invalid Photon response')
                data = {'features': data['features'][:8]}
                tmp = path.with_suffix('.tmp')
                tmp.write_text(json.dumps({'expires': time.time() + 604800, 'data': data}, ensure_ascii=False), encoding='utf-8')
                os.replace(tmp, path)
                return data
            except (requests.RequestException, ValueError):
                raise HTTPException(502, '地点搜索线路暂不可用。') from None
