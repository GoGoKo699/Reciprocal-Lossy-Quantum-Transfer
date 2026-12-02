import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import minimize, root


def chain_matrix(hopping, loss):
    return (
        np.diag(hopping, k=-1) - np.diag(hopping, k=1) - np.diag(loss / 2)
    )


def optimize_profile(bulk_loss, hopping_cap):
    def internal_slack(exposure):
        right_side_loss = np.cumsum((bulk_loss * exposure)[::-1])[::-1][1:]
        integrated_current = 2 * hopping_cap[1:-1] * np.sqrt(exposure[:-1] * exposure[1:])
        return integrated_current - (1 + right_side_loss)

    result = minimize(
        lambda exposure: bulk_loss @ exposure,
        np.ones(len(bulk_loss)),
        bounds=[(1e-9, None)] * len(bulk_loss),
        constraints=[{"type": "ineq", "fun": internal_slack}],
        method="SLSQP",
        options={"ftol": 1e-12, "maxiter": 2000},
    )
    assert result.success, result.message
    assert np.min(internal_slack(result.x)) > -1e-10
    return result.x, internal_slack(result.x)


def prepare(seed, loss, hopping_cap):
    interval = 1.0
    source = np.zeros(len(loss))
    source[0] = 1

    def propagate(source_pulses):
        amplitude = source.copy()
        for source_hopping in source_pulses:
            hopping = np.r_[source_hopping, hopping_cap[1:]]
            amplitude = expm(interval * chain_matrix(hopping, loss)) @ amplitude
        return amplitude

    pulses = root(lambda p: propagate(p)[1:] - seed, np.zeros(len(seed)), tol=1e-11)
    assert np.max(np.abs(pulses.x)) <= hopping_cap[0]
    amplitude = propagate(pulses.x)
    # For very small seeds the solver can stop for lack of relative progress.
    assert np.max(np.abs(amplitude[1:] - seed)) < 1e-10, pulses.message
    return amplitude, len(seed) * interval, np.max(np.abs(pulses.x))


def test_transfer(exposure, bulk_loss, hopping_cap, epsilon):
    loss = np.r_[0, bulk_loss, 0]
    current = np.r_[1 + np.cumsum((bulk_loss * exposure)[::-1])[::-1], 1]
    internal_hopping = np.minimum(
        current[1:-1] / (2 * np.sqrt(exposure[:-1] * exposure[1:])),
        hopping_cap[1:-1],
    )
    right_seed = epsilon / (hopping_cap[-1] * np.sqrt(exposure[-1]))
    left_floor = epsilon * current[0] / (hopping_cap[0] * np.sqrt(exposure[0]))
    seed = np.r_[epsilon * np.sqrt(exposure), right_seed]
    initial, preparation_time, preparation_peak = prepare(seed, loss, hopping_cap)
    duration = (initial[0] ** 2 - left_floor**2) / (epsilon**2 * current[0])
    assert duration > 0

    def evaluate(time, amplitude):
        left = np.sqrt(initial[0] ** 2 - current[0] * epsilon**2 * time)
        right = np.sqrt(initial[-1] ** 2 + epsilon**2 * time)
        source_hopping = epsilon * current[0] / (2 * np.sqrt(exposure[0]) * left)
        sink_hopping = epsilon / (2 * np.sqrt(exposure[-1]) * right)
        hopping = np.r_[source_hopping, internal_hopping, sink_hopping]
        assert np.all(hopping <= hopping_cap + 1e-12)
        return chain_matrix(hopping, loss) @ amplitude

    result = solve_ivp(evaluate, (0, duration), initial, rtol=2e-10, atol=2e-12)
    assert result.success, result.message
    ending = result.y[:, -1]
    assert np.max(np.abs(ending[1:-1] - seed[:-1])) < 2e-8
    assert abs(ending[-1] ** 2 - (initial[-1] ** 2 + epsilon**2 * duration)) < 2e-8
    return preparation_time + duration, ending[-1] ** 2, preparation_peak


def main():
    for bulk_loss in (np.array([1.0, 1.0]), np.ones(3), np.array([0.5, 1.3, 0.8])):
        hopping_cap = np.ones(len(bulk_loss) + 1)
        exposure, slack = optimize_profile(bulk_loss, hopping_cap)
        eta = 1 / (1 + bulk_loss @ exposure)
        print(f"loss {bulk_loss}, exposure {exposure}, slack {slack}, optimum {eta:.10f}")
        if len(bulk_loss) == 2:
            k = np.sqrt(np.prod(bulk_loss)) / (2 * hopping_cap[1])
            assert abs(eta - (np.sqrt(1 + k**2) - k) ** 2) < 1e-10
        if len(bulk_loss) == 3 and np.array_equal(bulk_loss, np.ones(3)):
            assert np.max(np.abs(exposure - np.array([4, 4, 1]) / 3)) < 1e-7
            assert abs(eta - 1 / 4) < 1e-10
            one_pass_factor = 0.8 * np.exp(-np.arctan(2))
            print(f"  analytic optimum 1/4, one-pass upper bound {one_pass_factor**2:.10f}")
        previous_yield = 0
        for epsilon in (0.06, 0.03, 0.015):
            elapsed, arrival, preparation_peak = test_transfer(exposure, bulk_loss, hopping_cap, epsilon)
            assert previous_yield < arrival < eta
            previous_yield = arrival
            print(f"  time {elapsed:9.3f}, arrival {arrival:.10f}, gap {eta - arrival:.4g}, "
                  f"source prep peak {preparation_peak:.4g}")


if __name__ == "__main__":
    main()
