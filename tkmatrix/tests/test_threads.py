"""Every pool of the package starts its workers with one thread per numerical library. Checked inside real workers, not timed."""
import ast
import multiprocessing
import pathlib
from concurrent.futures import ProcessPoolExecutor

import pytest

from tkmatrix.threads import one_thread_per_worker

threadpoolctl = pytest.importorskip("threadpoolctl")
pytestmark = pytest.mark.unit


def _threads(_):
    return sorted((library["user_api"], library["num_threads"]) for library in threadpoolctl.threadpool_info())


def test_the_workers_of_a_pool_have_one_thread_per_library():
    with multiprocessing.get_context("fork").Pool(2, initializer=one_thread_per_worker) as pool:
        in_workers = pool.map(_threads, range(4))
    assert in_workers and all(libraries and {n for _, n in libraries} == {1} for libraries in in_workers)


def test_the_workers_of_a_process_pool_executor_have_one_thread_per_library():
    context = multiprocessing.get_context("fork")
    with ProcessPoolExecutor(max_workers=2, mp_context=context, initializer=one_thread_per_worker) as executor:
        in_workers = list(executor.map(_threads, range(4)))
    assert in_workers and all(libraries and {n for _, n in libraries} == {1} for libraries in in_workers)


def _numba_threads(_):
    import numba
    return numba.get_num_threads()


def test_the_workers_run_the_numba_kernels_with_one_thread():
    with multiprocessing.get_context("fork").Pool(2, initializer=one_thread_per_worker) as pool:
        assert set(pool.map(_numba_threads, range(4))) == {1}


def test_the_recovery_workers_also_receive_the_report_lock():
    """The initializer of the recovery composes the limit and the lock (MATRIX._start_recovery_worker)."""
    from tkmatrix.tkmatrix_class import MATRIX
    context = multiprocessing.get_context("fork")
    lock = context.Lock()
    with ProcessPoolExecutor(max_workers=1, mp_context=context, initializer=MATRIX._start_recovery_worker,
                             initargs=(lock,)) as executor:
        result = executor.submit(_lock_and_threads).result()
    assert result == (True, {1})


def _lock_and_threads():
    from tkmatrix.tkmatrix_class import MATRIX
    return MATRIX._report_lock is not None, {n for _, n in _threads(None)}


def test_the_process_that_starts_the_pool_keeps_its_threads():
    before = _threads(None)
    with multiprocessing.get_context("fork").Pool(1, initializer=one_thread_per_worker) as pool:
        pool.map(_threads, range(1))
    assert _threads(None) == before


def test_without_threadpoolctl_nothing_breaks(monkeypatch):
    import builtins
    real_import = builtins.__import__

    def refuse(name, *args, **kwargs):
        if name == "threadpoolctl":
            raise ImportError(name)
        return real_import(name, *args, **kwargs)
    monkeypatch.setattr(builtins, "__import__", refuse)
    one_thread_per_worker()  # does not raise


def test_every_pool_of_the_package_has_the_initializer():
    """A new Pool or ProcessPoolExecutor added without the initializer is found here, whatever machine runs the test."""
    root = pathlib.Path(__file__).resolve().parents[1]
    missing = []
    for path in root.rglob("*.py"):
        if "tests" in path.parts or "ravex" in path.parts:        # ravex is a submodule that is not ours
            continue
        tree = ast.parse(path.read_text())
        for node in ast.walk(tree):
            if isinstance(node, ast.Call) and getattr(node.func, "id", getattr(node.func, "attr", None)) in ("Pool", "ProcessPoolExecutor"):
                if not any(keyword.arg == "initializer" for keyword in node.keywords):
                    missing.append(f"{path.relative_to(root)}:{node.lineno}")
    assert not missing, f"Pool without an initializer: {missing}"
