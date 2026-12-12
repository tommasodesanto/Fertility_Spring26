"""Rebuild one saved age-26 household Bellman comparison without model imports."""
from __future__ import annotations

from read_household import fecundity, load_case

import numpy as np


B, OLD_TENURE, I, J, Z = 46, 0, 0, 2, 4
DEAD = -1e10


def logsumexp(values, scale):
    """Stable inclusive value for a vector of discrete alternatives."""
    top = np.max(values)
    return top + scale * np.log(np.exp((values - top) / scale).sum())


def bracket(grid, value):
    """Return adjacent grid indices and the linear interpolation weight."""
    hi = int(np.clip(np.searchsorted(grid, value), 1, len(grid) - 1))
    lo = hi - 1
    weight = (value - grid[lo]) / (grid[hi] - grid[lo])
    return lo, hi, weight


def main():
    metadata, archive = load_case()
    namespaces = {
        group: metadata["serialized"][group]["__namespace__"]
        for group in ("solution", "P")
    }

    def read(group, name):
        """Read a named array from the hash-checked saved archive."""
        entry = namespaces[group][name]
        if isinstance(entry, dict):
            key = entry["__array__"]
            with np.load(archive, allow_pickle=False) as saved:
                return saved[key]
        return entry

    # Copy only the selected state's policy/value slices; discard large tensors.
    value_tensor = read("solution", "V")
    saved_value = float(value_tensor[B, 0, I, J, Z, 0, 0])
    value = value_tensor[:, :, I, J + 1, :, :, :].copy()
    del value_tensor

    policy_slices = {}
    for name in ("c_pol", "hR_pol", "bp_pol"):
        tensor = read("solution", name)
        policy_slices[name] = tensor[:, :, I, J, Z, :, :].copy()
        del tensor
    c_policy = policy_slices["c_pol"]
    h_policy = policy_slices["hR_pol"]
    b_policy = policy_slices["bp_pol"]
    del policy_slices

    tenure_tensor = read("solution", "tenure_probs")
    saved_tenure = tenure_tensor[B, OLD_TENURE, I, J, Z, :, :].copy()
    del tenure_tensor
    attempt_tensor = read("solution", "birth_count_action_probs")
    saved_attempt = attempt_tensor[B, OLD_TENURE, I, J, Z, 0, 0, :2].copy()
    del attempt_tensor

    grid = read("solution", "b_grid")
    housing = read("P", "H_own")
    income = read("P", "income")
    income_transition = read("P", "Pi_z")
    child_transition = read("P", "Pi_child")
    productivity = read("P", "z_grid")
    survival = read("P", "survival_probs")
    parameters = {
        name: read("P", name)
        for name in (
            "R_gross", "beta", "alpha_cons", "sigma", "chi", "delta",
            "tau_H", "hbar_first_child_jump", "child_benefit_curvature",
            "psi_child", "kappa_fert", "tenure_choice_kappa",
            "first_birth_fixed_cost", "age_start", "da",
            "fecundity_omega1", "fecundity_omega2", "fecundity_terminal_decay",
            "fecundity_terminal_age", "fecundity_tail_start_age",
        )
    }
    price = read("solution", "p_eq")
    financed_share = read("P", "phi")

    if grid[B] != 0 or survival[J] != 1 or parameters["sigma"] != 2:
        raise RuntimeError("This comparison requires b=0, survival=1, and sigma=2.")
    if not (len(price) == 1 and np.all(financed_share == financed_share[0])):
        raise RuntimeError("This comparison requires one market and a constant financed share.")
    if parameters["hbar_first_child_jump"] <= housing[0]:
        raise RuntimeError("Saved first-child housing floor no longer matches this comparison.")

    q = float(price[0])
    gross_return = float(parameters["R_gross"])
    alpha = float(parameters["alpha_cons"])
    beta = float(parameters["beta"])
    scale_tenure = float(parameters["tenure_choice_kappa"])

    def continuation(next_assets, tenure, n, m):
        """Compute beta E[V']: average child aging within each next income."""
        expected_value = 0.0
        for next_z, income_weight in enumerate(income_transition[Z]):
            child_expectation = 0.0
            for next_m in range(4):
                next_value = value[:, tenure, next_z, n, next_m]
                child_expectation += (
                    child_transition[m, next_m, n]
                    * np.interp(next_assets, grid, next_value)
                )
            expected_value += income_weight * child_expectation
        return beta * expected_value

    def flow_utility(consumption, service, m):
        """Current utility, including the child benefit at home."""
        equivalence_scale = ((2 + 0.7 * m) / 2) ** (
            0.7 * (parameters["sigma"] - 1)
        )
        child_benefit = 0.0
        if m:
            child_benefit = parameters["psi_child"] * m ** (
                1 - parameters["child_benefit_curvature"]
            )
        composite = consumption**alpha * service ** (1 - alpha)
        return (
            equivalence_scale * composite ** (1 - parameters["sigma"])
            / (1 - parameters["sigma"])
            + child_benefit
        )

    def node_value(wealth_index, tenure, n, m):
        """Evaluate flow and continuation at saved policies for one grid node."""
        consumption = float(c_policy[wealth_index, tenure, n, m])
        next_assets = float(b_policy[wealth_index, tenure, n, m])
        child_floor = parameters["hbar_first_child_jump"] if m else 0.0
        if tenure == 0:
            service = float(h_policy[wealth_index, 0, n, m]) - child_floor
        else:
            service = parameters["chi"] * (housing[tenure - 1] - child_floor)
        if service <= 0:
            return DEAD, np.nan, np.nan
        flow = flow_utility(consumption, service, m)
        cont = continuation(next_assets, tenure, n, m)
        return flow + cont, flow, cont

    def destination_values(n, m):
        """Evaluate renter and owner destinations at the observed wealth state."""
        values, components = [], []
        for tenure in range(6):
            transaction_assets = grid[B]
            if tenure:
                transaction_assets -= q * housing[tenure - 1] / gross_return

            # Income enters the purchase screen and spending budget R*a+y;
            # it is not added to the transaction grid point a.
            y = income[I, J] * productivity[Z]
            if tenure:
                down_payment = (
                    (1 - financed_share[0]) * q * housing[tenure - 1] - y
                ) / gross_return
                debt_floor = max(
                    (-financed_share[0] * q * housing[tenure - 1] - y)
                    / gross_return,
                    grid[0],
                )
            else:
                down_payment, debt_floor = 0.0, grid[0]

            if tenure and (grid[B] < down_payment or transaction_assets < debt_floor):
                value, flow, cont = DEAD, np.nan, np.nan
            elif tenure == 0:
                value, flow, cont = node_value(B, tenure, n, m)
            else:
                lo, hi, weight = bracket(grid, transaction_assets)
                left = node_value(lo, tenure, n, m)
                right = node_value(hi, tenure, n, m)
                # Interpolate values and their displayed components, not policies.
                value = (1 - weight) * left[0] + weight * right[0]
                flow = (1 - weight) * left[1] + weight * right[1]
                cont = (1 - weight) * left[2] + weight * right[2]
            values.append(value)
            components.append((flow, cont, value))
        return np.asarray(values), components

    inclusive_values = []
    tenure_probability_errors = []
    for n, m, label in ((0, 0, "no birth"), (1, 1, "first birth")):
        values, components = destination_values(n, m)
        inclusive = logsumexp(values, scale_tenure)
        rebuilt_probabilities = np.exp((values - values.max()) / scale_tenure)
        rebuilt_probabilities /= rebuilt_probabilities.sum()
        saved_probabilities = saved_tenure[n, m]

        availability = "two rooms unavailable" if m else "two rooms available"
        print(f"\n{label} (n,m)=({n},{m}); {availability}")
        print("Destination values use saved policies.")
        print("tenure / rooms       flow   continuation       total")
        for tenure, (flow, cont, total) in enumerate(components):
            if total > DEAD / 2:
                destination = "rent" if tenure == 0 else f"{housing[tenure - 1]:g} rooms"
                print(f"{destination:>14} {flow:11.7f} {cont:14.7f} {total:11.7f}")
            else:
                destination = "rent" if tenure == 0 else f"{housing[tenure - 1]:g} rooms"
                print(f"{destination:>14}  infeasible")

        error = np.max(np.abs(rebuilt_probabilities - saved_probabilities))
        tenure_probability_errors.append(error)
        print(f"inclusive value={inclusive:.9f}; max tenure-probability error={error:.3g}")
        inclusive_values.append(inclusive)

    pi = fecundity(parameters, J)
    attempt_utility = (
        (1 - pi) * inclusive_values[0]
        + pi * (inclusive_values[1] - parameters["first_birth_fixed_cost"])
    )
    birth_value = logsumexp(
        np.array([inclusive_values[0], attempt_utility]), parameters["kappa_fert"]
    )
    attempt_probabilities = np.exp(
        (np.array([inclusive_values[0], attempt_utility])
         - max(inclusive_values[0], attempt_utility))
        / parameters["kappa_fert"]
    )
    attempt_probabilities /= attempt_probabilities.sum()
    p_try, p_no_try = attempt_probabilities[1], attempt_probabilities[0]
    p_birth = pi * p_try
    saved_p_no_try, saved_p_try = saved_attempt
    attempt_probability_error = max(
        abs(p_try - saved_p_try), abs(p_no_try - saved_p_no_try)
    )

    value_error = abs(birth_value - saved_value)

    print(f"\nP(try)={p_try:.9f}; pi={pi:.9f}; P(birth)=pi*P(try)={p_birth:.9f}")
    print(f"attempt utility={attempt_utility:.9f}; reconstructed V={birth_value:.9f}")
    print(f"attempt gap={attempt_utility - inclusive_values[0]:.9f}")
    print(
        "max errors: "
        f"tenure probability={max(tenure_probability_errors):.3g}; "
        f"attempt probability={attempt_probability_error:.3g}; "
        f"V={value_error:.3g}"
    )

    if not np.all(np.isfinite(tenure_probability_errors)):
        raise RuntimeError("Tenure probability reconstruction error is not finite.")
    if max(tenure_probability_errors) > 3e-7:
        raise RuntimeError("Tenure probability reconstruction exceeds 3e-7.")
    if not np.isfinite(attempt_probability_error):
        raise RuntimeError("Attempt probability reconstruction error is not finite.")
    if attempt_probability_error > 1e-11:
        raise RuntimeError("Attempt probability reconstruction exceeds 1e-11.")
    if not np.isfinite(value_error):
        raise RuntimeError("Value reconstruction error is not finite.")
    if value_error > 1e-11:
        raise RuntimeError("Value reconstruction exceeds 1e-11.")


if __name__ == "__main__":
    main()
