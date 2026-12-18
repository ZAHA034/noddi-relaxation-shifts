"""Memory watcher for one E1 job: every 30 s sums the RSS of the job's process tree (root PID and descendants) into a log;
above the limit it kills that tree only (SIGTERM, then SIGKILL after 10 s). Exits when the root process ends.
Usage: python -I -B memwatch.py <root_pid> <limit_mb> <log> [interval_s]"""
import os, signal, sys, time

def tree(root):
    kids = {}
    for d in os.listdir("/proc"):
        if d.isdigit():
            try:
                with open(f"/proc/{d}/stat") as fh:
                    st = fh.read()
                ppid = int(st[st.rfind(")") + 2:].split()[1])
                kids.setdefault(ppid, []).append(int(d))
            except (OSError, ValueError, IndexError):
                pass
    out, todo = [], [root]
    while todo:
        p = todo.pop()
        out.append(p)
        todo += kids.get(p, [])
    return out

def rss_mb(pid):
    try:
        with open(f"/proc/{pid}/status") as fh:
            for ln in fh:
                if ln.startswith("VmRSS:"):
                    return int(ln.split()[1]) / 1024.0
    except OSError:
        pass
    return 0.0

def main():
    root, limit, log = int(sys.argv[1]), float(sys.argv[2]), sys.argv[3]
    iv = float(sys.argv[4]) if len(sys.argv) > 4 else 30.0
    peak = 0.0
    while os.path.exists(f"/proc/{root}"):
        ps = tree(root)
        tot = sum(rss_mb(p) for p in ps)
        peak = max(peak, tot)
        with open(log, "a") as fh:
            fh.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} root={root} n_proc={len(ps)} rss_mb={tot:.0f} peak_mb={peak:.0f}\n")
        if tot > limit:
            with open(log, "a") as fh:
                fh.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} LIMIT {limit:.0f} MB exceeded: killing {ps}\n")
            for p in reversed(ps):
                try: os.kill(p, signal.SIGTERM)
                except OSError: pass
            time.sleep(10)
            for p in reversed(ps):
                try: os.kill(p, signal.SIGKILL)
                except OSError: pass
            return
        time.sleep(iv)
    with open(log, "a") as fh:
        fh.write(f"{time.strftime('%Y-%m-%d %H:%M:%S')} root={root} ended; peak_mb={peak:.0f}\n")

if __name__ == "__main__":
    main()
