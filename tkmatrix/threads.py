"""
Threads of the numerical libraries inside the processes of a pool.

A pool is the parallelism of the run: every worker is one process on one core. The BLAS and OpenMP libraries that numpy,
scipy and astropy use start a thread per core by default in each worker, so a pool of 8 workers on 8 cores can run 64
threads that wait for one another. Whether it shows depends on the size of the operations and on the build of the
libraries: it was not seen in a test on a single sector with an astropy 7 on Linux (WSL), and a machine where the BLS search
used every core of the server on its own was reported by the owner. One thread per worker is never worse for the workers,
which is why every pool of the package starts with ``one_thread_per_worker``.
"""
import numba


def one_thread_per_worker(*_):
    """
    Pool initializer: the parallel kernels of numba (wotan, TLS) and the BLAS and OpenMP libraries already loaded in this
    process work with one thread. Without threadpoolctl the libraries are left as they are. The arguments are ignored so that it can be the initializer of a pool whose workers also receive other arguments.
    """
    # threadpoolctl does not reach the workqueue layer of numba
    numba.set_num_threads(1)
    try:
        from threadpoolctl import threadpool_limits
    except ImportError:
        return
    # Called without ``with``: the limit stays for the life of the worker process.
    threadpool_limits(limits=1)
