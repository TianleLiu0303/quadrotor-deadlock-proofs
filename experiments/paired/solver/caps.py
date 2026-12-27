"""Same cap grid, seeds, local objective, refinement and agreement for all."""

from . import selectors6


def schedule(poses, arm, lb_um):
    assert arm in ["plain", "scan", "guess", "prune", "bound"]
    assert arm in ("bound", "prune") or not lb_um
    scan = arm in ("scan", "guess") and selectors6.rule(poses, "scan")
    mid = [
        sorted([k for k in poses if poses[k][1] == s], key=lambda k: poses[k][0][1])[1] for s in [1, -1]
    ]
    guess = max(0, int((0.285 - poses[mid[1]][0][0] + poses[mid[0]][0][0]) * 500000)) if scan else 0
    # Heuristic, not a certificate. No claim that modes bypassed here are impossible.
    offset = guess if arm == "guess" else (lb_um if arm == "bound" else 0)
    out = []

    def offer(kind, cap, n, steps=4):
        out.append(dict(kind=kind, um=cap, n=n, count=steps))

    if not lb_um and not scan:
        offer("F", 0, 15)
    # A bound can add an earlier low-depth option but cannot displace
    # the original cap or its original horizon and warm start.
    grid = (6000, 12000, 24000, 48000)
    targets = sorted(set(grid) | {offset + scale for scale in grid})
    for cap in targets:
        if cap >= lb_um:
            offer("cap", cap, 16 if 19000 <= cap <= 24500 else 15)
    if scan:
        offer("F", 0, 15)
    offer("free", None, 15, 8)
    offer("long", None, 16, 14)
    offer("mirror", None, 16, 14)
    return out, dict(lb_um=lb_um, offset=offset, guess=guess, scan=scan)
