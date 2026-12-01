"""Short HTTP responses and serialized background GEE jobs; no synthetic data.

Only public national cached snapshots are readable without the private Worker token.
All arbitrary computations remain behind the original authentication dependency.
"""
import itertools,json,logging,os,queue,threading,time
from pathlib import Path
from homepage_gee import SCHEMA,PRODUCTS,cached_calculate,worker_cache_path,full_month

class HomeJobs:
    def __init__(self,run_gee,download_map):
        self.run_gee,self.download_map=run_gee,download_map
        self.lock=threading.RLock();self.entries={};self.queue=queue.PriorityQueue()
        self.counter=itertools.count();self.stop=threading.Event();self.thread=None
        self.active=None;self.started_at=None;self.phase='idle';self.chunks=0
        self.boundary_path=Path(__file__).resolve().parent/'home_national_boundaries.json'

    def national(self,operation,year,month,metric):
        return dict(operation=operation,year=year,month=7 if operation=='annual' else month,
                    metric='temperature' if operation!='map' else metric,code='100000',
                    boundary=json.loads(self.boundary_path.read_text(encoding='utf-8')))

    @staticmethod
    def read(payload):
        path=worker_cache_path(payload)
        try:
            saved=json.loads(path.read_text(encoding='utf-8'))
            if saved['expires']>time.time():return saved['data']
        except (OSError,ValueError,KeyError):pass

    def snapshot(self,operation,year,month,metric):
        payload=self.national(operation,year,month,metric)
        data=self.read(payload)
        if data:return data
        with self.lock:entry=self.entries.get(str(worker_cache_path(payload)))
        if entry:return entry.copy()
        return {'status':'not_precomputed','schema':SCHEMA,'message':'该年月尚未预计算。'}

    def get(self,payload):
        if payload['operation']!='annual' and not full_month(payload['year'],payload['month']):
            return {'status':'unavailable','message':'该月份没有完整数据。'}
        saved=self.read(payload)
        if saved:return saved
        key=str(worker_cache_path(payload))
        with self.lock:
            previous=self.entries.get(key)
            if previous and (previous['status'] in ('loading','partial') or previous.get('retry_at',0)>time.time()):return previous.copy()
            if self.queue.qsize()>=24:return {'status':'busy','retry_after':3}
            self.entries[key]={'status':'loading','retry_after':1,'schema':SCHEMA}
            self.queue.put((2 if payload['operation']=='annual' else 0,next(self.counter),key,payload))
            if not self.thread or not self.thread.is_alive():
                self.thread=threading.Thread(target=self.work,name='national-gee-cache',daemon=True);self.thread.start()
            return self.entries[key].copy()

    def slot(self,operation):
        # Yield the existing GEE lock between aggregation batches, allowing regional
        # queries to proceed while an annual overview is being built.
        for attempt in range(150):
            if self.stop.is_set():raise RuntimeError('Worker stopping')
            try:
                self.phase='waiting_for_gee'
                def execute():
                    self.phase='gee_request'
                    result=operation();self.chunks+=1;self.phase='between_requests'
                    return result
                return self.run_gee(execute)
            except Exception as error:
                if getattr(error,'status_code',None)!=429:raise
                self.stop.wait(2)
        raise RuntimeError('GEE remained busy')

    def work(self):
        while not self.stop.is_set():
            try:_,_,key,payload=self.queue.get(timeout=1)
            except queue.Empty:continue
            began=time.monotonic()
            self.active={k:payload[k] for k in ('operation','year','month','metric')};self.started_at=time.time();self.chunks=0
            try:
                self.slot(lambda:None) # Initialize authenticated EE before graph construction.
                def progress(data):
                    with self.lock:self.entries[key]={**data,'retry_after':2}
                result=cached_calculate(payload,self.download_map,self.slot,progress)
                result.setdefault('status','ready');result['compute_seconds']=round(time.monotonic()-began,3)
                with self.lock:self.entries[key]=result
                logging.getLogger('uvicorn.error').info('National %s %s-%s %s ready in %.2fs',payload['operation'],payload['year'],payload['month'],payload['metric'],time.monotonic()-began)
            except Exception as error:
                # Do not leak request bodies, service-account details or authentication.
                detail=getattr(error,'detail',{})
                reason=detail.get('message','') if isinstance(detail,dict) else ''
                logging.getLogger('uvicorn.error').error('National %s failed (%s): %s',payload['operation'],type(error).__name__,reason)
                with self.lock:self.entries[key]={'status':'unavailable','schema':SCHEMA,'retry_at':time.time()+30,'message':'真实 GEE 计算未完成，请稍后重试。','error_type':detail.get('error_type',type(error).__name__) if isinstance(detail,dict) else type(error).__name__,'reason':reason[:350]}
            finally:self.active=None;self.phase='idle';self.queue.task_done()

    def health(self):
        return {'revision':3,'active':self.active,'elapsed_seconds':round(time.time()-self.started_at,1) if self.active else 0,
                'phase':self.phase,'completed_requests':self.chunks,'queued':self.queue.qsize(),
                'thread_alive':bool(self.thread and self.thread.is_alive())}

    def start_default(self):
        if os.getenv('MELON_HOME_PRECOMPUTE','1')=='0' or not self.boundary_path.is_file():return
        for operation,metric in [('map','temperature'),('map','ndvi'),('monthly','temperature'),('annual','temperature')]:
            self.get(self.national(operation,2025,7,metric))
        # A single preceding-year comparison is useful for immediate time switching;
        # never load all 27 years at startup.
        for metric in PRODUCTS:self.get(self.national('map',2024,7,metric))
