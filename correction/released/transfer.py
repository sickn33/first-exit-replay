"""Exact rational transfer rules for low-thrust reachability bounds.

Vehicle tuple: (thrust, wet, dry, Isp) in consistent positive integer units.
Speeds use the same nonnegative integer unit.
A False result leaves physical reachability undecided.
"""
from fractions import Fraction as F


def _validate_vehicle(vehicle):
    if len(vehicle) != 4 or any(type(i) is not int for i in vehicle):
        raise TypeError("each vehicle needs four integer inputs")
    thrust, wet, dry, isp = vehicle
    if not (thrust > 0 and wet > dry > 0 and isp > 0):
        raise ValueError("invalid thrust, mass or specific impulse")
    return thrust, wet, dry, isp


def checks(
    ref,
    design,
    bound,
    target,
    umin_ref=(0, 1),
    umin_design=(0, 1),
    avail_ratio=(1, 1),
    avail_ratio_min=None,
):
    """Evaluate exact rational guards for universal acceleration-history inclusion.

    Optional rational tuples (num, den):
    - umin_ref: minimum nonzero throttle floor u_min,A in [0, 1) on reference A.
    - umin_design: minimum nonzero throttle floor u_min,B in [0, 1] on design B.
    - avail_ratio: upper bound rho_sup >= sup_t (psi_B(t) / psi_A(t)) > 0 on burn availability.
    - avail_ratio_min: lower bound 0 < rho_inf <= inf_t (psi_B(t) / psi_A(t)) on burn availability.
      Defaults to avail_ratio (constant ratio across burns) when omitted.
    """
    for vehicle in (ref, design):
        _validate_vehicle(vehicle)
    if type(bound) is not int or type(target) is not int or min(bound, target) < 0:
        raise ValueError("speeds must be nonnegative integers in the same units")
    tr, wr, dr, ir = ref
    tb, wb, db, ib = design
    ua_min = F(*umin_ref)
    ub_min = F(*umin_design)
    rho_sup = F(*avail_ratio)
    rho_inf = rho_sup if avail_ratio_min is None else F(*avail_ratio_min)
    if not (0 <= ua_min < 1 and 0 <= ub_min <= 1 and 0 < rho_inf <= rho_sup):
        raise ValueError("invalid throttle floor or availability ratio")
    exponent = F(ib, ir)
    p, q = exponent.numerator, exponent.denominator
    r, ref_r = F(wb, db), F(wr, dr)
    h = F(tb * wr, tr * wb)
    h_eff = h * rho_sup
    guards = dict(
        target=target > bound,
        budget=r ** p <= ref_r ** q,
        initial=h_eff <= 1,
        terminal=(h_eff ** q) * (r ** (q - p)) <= 1,
    )
    if ua_min > 0:
        # Require u_min,A <= u_B * (psi_B / psi_A) * h * exp(q(1/c_B - 1/c_A))
        # for all u_B >= u_min,B and all q in [0, D_B].
        if ub_min == 0:
            guards["throttle_floor"] = False
        else:
            floor_ratio = (ub_min * h * rho_inf) / ua_min
            guards["throttle_floor"] = (floor_ratio >= 1) and (
                (floor_ratio ** q) * (r ** (q - p)) >= 1
            )
    return guards


def transfer(
    ref,
    design,
    bound,
    target,
    umin_ref=(0, 1),
    umin_design=(0, 1),
    avail_ratio=(1, 1),
    avail_ratio_min=None,
):
    return all(
        checks(
            ref,
            design,
            bound,
            target,
            umin_ref=umin_ref,
            umin_design=umin_design,
            avail_ratio=avail_ratio,
            avail_ratio_min=avail_ratio_min,
        ).values()
    )
