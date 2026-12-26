"""Run original RC3 A79 on a spawn-only host, changing only worker transport.

The frozen run79.py reads panels from a global created by setup() inside
__main__. RC3's fork pool inherits this variable. Spawned workers need the
same global explicitly passed once via their initializer. This wrapper leaves
the .py files, setup, task, job list, RNG, calculations and aggregation intact.
"""
import hashlib, multiprocessing, os, runpy, sys, time
from concurrent.futures import ProcessPoolExecutor, as_completed
from pathlib import Path

def _install_paths(root):
    sys.path[:0] = [str(root/'a79/src'), str(root/'a76/run')]

def _init_worker(root, panels):
    global _worker
    _install_paths(root)
    import run79
    if Path(run79.__file__).resolve() != root/'a79/src/run79.py':
        raise RuntimeError('Unexpected run79 import')
    run79.panels = panels
    _worker = run79.task

def _work(args):
    return _worker(*args)

def _queue(name, fn, jobs):
    panels = fn.__globals__['panels']
    if name != 'A79' or fn.__name__ != 'task' or len(panels) != 36 or len(jobs) != 720:
        raise RuntimeError('Unexpected A79 workload')
    root = Path(os.environ['ROOT']).resolve()
    started = time.monotonic()
    last = 0
    with ProcessPoolExecutor(max_workers=int(os.getenv('P6_WORKERS','7')),
            mp_context=multiprocessing.get_context('spawn'),
            initializer=_init_worker, initargs=(root, panels)) as pool:
        futures = [pool.submit(_work, job) for job in jobs]
        for j, future in enumerate(as_completed(futures), 1):
            future.result()
            now = time.monotonic()
            if j == 1 or j == len(futures) or now-last > 25:
                print(name, j, 'of', len(futures), 'elapsed', round(now-started,2), flush=True)
                last = now

def launch():
    if not __debug__:
        raise RuntimeError('Python assertions required')
    root = Path(os.environ['ROOT']).resolve()
    script = root/'a79/src/run79.py'
    tools = root/'a76/run/tools76.py'
    for file, digest in [
        (script, '30c7cf32ee07baf0bd9e0777dc9fce78302e166cf958bcce616f7b26d598fbee'),
        (tools, 'd4fdc5158bc90b94e83a6e68d25f226ea881416020241f95f81bc0b2c8ade8d1')]:
        if hashlib.sha256(file.read_bytes()).hexdigest() != digest:
            raise RuntimeError('A79 adapter expects the untouched RC3 sources')
    _install_paths(root)
    import tools76
    if Path(tools76.__file__).resolve() != tools:
        raise RuntimeError('Unexpected tools76 import')
    original = tools76.queue
    try:
        tools76.queue = _queue
        runpy.run_path(str(script), run_name='__main__')
    finally:
        tools76.queue = original
