"""A stopped run gives back what it held: the entries it added to the module caches (markers._RECENT,
trajectory._CACHE, communication._graphs) are dropped, those of earlier runs kept; parallel Leiden stopped ends at
once (its worker processes ended, its shared memory unlinked) and runs again normally."""
import glob, os, sys, time
import numpy as np


def main():
    import multiprocessing as mp
    import igraph
    from stagent import jobs, markers, trajectory, communication

    # 1. caches: an earlier run's entries stay, the stopped run's go
    markers._recall("probe", "earlier", lambda: np.zeros(3))
    trajectory._cache_for("earlier")
    with communication._graphs_lock:
        communication._graphs["earlier"] = (np.zeros(1), np.zeros(1), np.zeros(1))

    def work():
        markers._recall("probe", "stopped", lambda: np.zeros(3))
        trajectory._cache_for("stopped")
        with communication._graphs_lock:
            communication._graphs["stopped"] = (np.zeros(1), np.zeros(1), np.zeros(1))
        while True:
            time.sleep(0.05)
            jobs.checkpoint()
    r = jobs.spawn("caches", work)
    time.sleep(0.5)
    jobs.stop("caches")
    r.thread.join(30)
    assert not r.thread.is_alive()
    assert ("probe", "earlier") in markers._RECENT and ("probe", "stopped") not in markers._RECENT, list(markers._RECENT)
    assert "earlier" in trajectory._CACHE and "stopped" not in trajectory._CACHE, list(trajectory._CACHE)
    assert "earlier" in communication._graphs and "stopped" not in communication._graphs, list(communication._graphs)
    print("stopped run: the cache entries it added dropped, those of earlier runs kept")

    # 2. parallel Leiden stopped: ends at once, no workers or shared memory left; then runs again
    n = 200_000
    rng = np.random.default_rng(0)
    src = np.repeat(np.arange(n), 10).astype(np.int64)
    dst = rng.integers(0, n, n * 10)
    wt = np.ones(len(src))
    g = igraph.Graph(n=n, edges=np.c_[src, dst])
    g.es["weight"] = wt
    g["edges"] = (src, dst, wt)
    nbr = rng.integers(0, n, (n, 5))
    real = markers.leiden_workers
    markers.leiden_workers = lambda *a, **k: 2
    shm0 = set(glob.glob("/dev/shm/psm_*"))
    res = {}

    def leiden():
        res["out"] = markers._leiden_many(g, nbr, [0.5, 1.0, 2.0, 4.0], 0)
    try:
        r = jobs.spawn("leiden", leiden)
        for _ in range(300):  # (until the workers run)
            time.sleep(0.1)
            if len(mp.active_children()) >= 2:
                break
        time.sleep(1.0)
        t0 = time.time()
        jobs.stop("leiden")
        r.thread.join(60)
        dt = time.time() - t0
        assert not r.thread.is_alive() and "out" not in res, "the stopped Leiden run did not end"
        time.sleep(1.0)
        left = [p for p in mp.active_children()]
        assert dt < 5 and not left, (dt, left)
        if sys.platform.startswith("linux"):
            assert not (set(glob.glob("/dev/shm/psm_*")) - shm0), "shared memory left"
        print(f"parallel Leiden stopped: ended {dt:.1f} s after Stop, no worker or shared memory left")
        r = jobs.spawn("leiden", leiden)
        r.thread.join(900)
        assert len(res.get("out", [])) == 4, res.keys()
        print("and runs again normally")
    finally:
        markers.leiden_workers = real
    print("ok")


if __name__ == "__main__":
    main()
