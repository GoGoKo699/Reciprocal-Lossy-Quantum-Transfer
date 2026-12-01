"""Reproduce the finite-chain shaped-pulse examples with NumPy and SciPy."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import root, minimize


def chain_matrix(hopping, loss):
    return np.diag(hopping, k=-1) - np.diag(hopping, k=1) - np.diag(loss / 2)


def optimal_profile(bulk_loss, caps):
    def slack(profile):
        future_loss = np.cumsum((bulk_loss * profile)[::-1])[::-1][1:]
        return 2 * caps[1:-1] * np.sqrt(profile[:-1] * profile[1:]) - 1 - future_loss

    optimum = minimize(
        lambda profile: bulk_loss @ profile,
        np.ones(len(bulk_loss)),
        bounds=[(1e-10, None)] * len(bulk_loss),
        constraints=[{"type": "ineq", "fun": slack}],
        method="SLSQP",
        options={"ftol": 1e-12, "maxiter": 2000},
    )
    assert optimum.success, optimum.message
    assert min(slack(optimum.x)) > -1e-10
    return optimum.x


def prepare_receiver_seed(receiver_amplitude, loss, caps):
    """Use fixed-length source pulses to seed the receiver with an empty bulk."""
    initial = np.zeros(len(loss))
    initial[0] = 1
    downstream_target = np.zeros(len(loss) - 1)
    downstream_target[-1] = receiver_amplitude

    def propagate(source_pulses):
        state = initial.copy()
        for source_hop in source_pulses:
            state = expm(chain_matrix(np.r_[source_hop, caps[1:]], loss)) @ state
        return state

    pulse_count = len(downstream_target)
    result = root(
        lambda pulses: propagate(pulses)[1:] - downstream_target,
        np.zeros(pulse_count),
        tol=1e-11,
    )
    peak = np.max(np.abs(result.x))
    state = propagate(result.x)
    assert np.max(np.abs(state[1:] - downstream_target)) < 1e-12
    assert peak <= caps[0]
    return state, float(pulse_count), peak


def test_transfer(profile, bulk_loss, caps, duration, reserve_coefficient=3.0):
    loss = np.r_[0, bulk_loss, 0]
    v = np.sqrt(profile)
    f = np.r_[1 + np.cumsum((bulk_loss * profile)[::-1])[::-1], 1]
    internal = f[1:-1] / (2 * v[:-1] * v[1:])
    assert np.all(internal <= caps[1:-1] + 1e-10)
    alpha, beta = f[0] / (2 * v[0]), 1 / (2 * v[-1])
    generator = chain_matrix(internal, bulk_loss)
    drive = np.zeros(len(profile))
    drive[0], drive[-1] = alpha, -beta
    assert np.max(np.abs(generator @ v + drive)) < 1e-12
    reserve = reserve_coefficient / duration**2
    initial, preparation_time, preparation_peak = prepare_receiver_seed(
        np.sqrt(reserve), loss, caps
    )

    def envelope(time):
        return np.sin(np.pi * time / duration) / np.sqrt(duration)

    def forced_response(time, state):
        y = state[:-2]
        h = envelope(time)
        return np.r_[generator @ y + h * drive, 2 * alpha * h * y[0], 2 * beta * h * y[-1]]

    response = solve_ivp(
        forced_response,
        (0, duration),
        np.zeros(len(profile) + 2),
        dense_output=True,
        rtol=3e-11,
        atol=3e-13,
    )
    assert response.success
    drain, arrival = response.y[-2:, -1]
    scale_squared = (initial[0] ** 2 - reserve) / drain
    scale = np.sqrt(scale_squared)

    def end_hops(time):
        drained, received = response.sol(time)[-2:]
        source = reserve + scale_squared * (drain - drained)
        receiver = reserve + scale_squared * received
        assert np.all(source > 0) and np.all(receiver > 0), "Endpoint reserve exhausted"
        return (
            scale * alpha * envelope(time) / np.sqrt(source),
            scale * beta * envelope(time) / np.sqrt(receiver),
        )

    def physical_dynamics(time, amplitude):
        source_hop, receiver_hop = end_hops(time)
        hoppings = np.r_[source_hop, internal, receiver_hop]
        assert np.all(np.abs(hoppings) <= caps + 1e-10), "Hopping cap exceeded"
        return chain_matrix(hoppings, loss) @ amplitude

    source_samples, receiver_samples = end_hops(np.linspace(0, duration, 2001))
    peak = np.max(np.abs([source_samples, receiver_samples]), axis=1)
    assert np.all(peak <= caps[[0, -1]])
    physical = solve_ivp(
        physical_dynamics, (0, duration), initial, rtol=3e-11, atol=3e-13
    )
    assert physical.success
    final_state = physical.y[:, -1]
    assert abs(final_state[0] ** 2 - reserve) < 3e-9
    assert np.max(np.abs(final_state[1:-1] - scale * response.y[:-2, -1])) < 3e-9
    predicted = reserve + scale_squared * arrival
    assert abs(final_state[-1] ** 2 - predicted) < 3e-9
    return preparation_time + duration, predicted, preparation_peak, peak


def main():
    for bulk_loss in (np.ones(2), np.ones(3), np.array([0.5, 1.3, 0.8])):
        caps = np.ones(len(bulk_loss) + 1)
        profile = optimal_profile(bulk_loss, caps)
        optimum = 1 / (1 + bulk_loss @ profile)
        print(f"loss {bulk_loss}, optimal yield {optimum:.10f}")
        preceding_gap = np.inf
        for duration in (60.0, 120.0, 240.0, 480.0):
            total_time, probability, preparation_peak, pulse_peaks = test_transfer(
                profile, bulk_loss, caps, duration
            )
            gap = optimum - probability
            assert 0 < gap < preceding_gap
            if np.isfinite(preceding_gap):
                assert 3.7 < preceding_gap / gap < 4.3
            preceding_gap = gap
            print(
                f"  time {total_time:5.0f}, arrival {probability:.10f}, "
                f"gap {gap:.4g}, T² gap {duration**2 * gap:.4g}, "
                f"sampled peaks {pulse_peaks}, prep peak {preparation_peak:.4g}"
            )


if __name__ == "__main__":
    main()
