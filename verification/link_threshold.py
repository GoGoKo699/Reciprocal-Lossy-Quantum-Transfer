"""Check coherent pulses on either side of the four-site link threshold."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

from exact_profile import prepare
from finite_duration import chain_matrix, optimal_profile, test_transfer

DIMER_SCALE = np.sqrt(5)
PAIR_COST = (DIMER_SCALE + 1) / (DIMER_SCALE - 1)
CENTER_CAP = DIMER_SCALE / 2
EXPOSURE = np.array([PAIR_COST**2, PAIR_COST, PAIR_COST, 1]) / DIMER_SCALE
FLUX = np.r_[1 + np.cumsum(EXPOSURE[::-1])[::-1], 1]
CENTRAL_EXPOSURE = EXPOSURE[1]
LAG = CENTRAL_EXPOSURE / FLUX[2]
LOSS = np.array([0, 1, 1, 1, 1, 0])


def critical_profiles(duration):
    """Positive profiles from the sine-squared envelope and its derivatives."""
    cutoff = 4.0
    omega = np.pi / duration
    curvature = 2 * CENTRAL_EXPOSURE * LAG / FLUX[[1, 3]]

    def profile(time):
        u = np.sin(omega * time) ** 2 / np.sqrt(duration)
        first = omega * np.sin(2 * omega * time) / np.sqrt(duration)
        second = 2 * omega**2 * np.cos(2 * omega * time) / np.sqrt(duration)
        third = -4 * omega**3 * np.sin(2 * omega * time) / np.sqrt(duration)
        left, right = u + LAG * first, u - LAG * first
        left_prime, right_prime = first + LAG * second, first - LAG * second
        normalized = np.array([
            left + curvature[0] * second, left, right, right + curvature[1] * second
        ])
        derivative = np.array([
            left_prime + curvature[0] * third, left_prime,
            right_prime, right_prime + curvature[1] * third,
        ])
        assert np.all(normalized > 0)
        population = EXPOSURE * normalized**2
        change = 2 * EXPOSURE * normalized * derivative
        internal_flux = FLUX[1:-1] * normalized[:-1] * normalized[1:]
        assert np.allclose(change[1:-1], internal_flux[:-1] - internal_flux[1:] - population[1:-1])
        internal_hopping = np.array([1.0, CENTER_CAP, 1.0])
        departure = change[0] + population[0] + internal_flux[0]
        arrival = internal_flux[-1] - population[-1] - change[-1]
        w1, w3 = PAIR_COST - 1, PAIR_COST * (PAIR_COST - 1)
        defect = (w1 * FLUX[1] * curvature[0] ** 2 + w3 * FLUX[3] * curvature[1] ** 2) * second**2 / 2
        return population, internal_hopping, departure, arrival, defect

    start, stop = cutoff, duration - cutoff
    receiver_seed = 4 * profile(start)[0][-1]
    source_reserve = 4 * profile(stop)[0][0]
    return profile, start, stop, receiver_seed, source_reserve


def slack_profiles(duration, alpha=0.08):
    """Exact scalar response to a two-sided exponential on the left pair."""
    midpoint = duration / 2
    rising_ratio = (1 - LAG * alpha) / (1 + LAG * alpha)
    falling_ratio = 1 / rising_ratio

    def rising_response(time):
        return rising_ratio * np.exp(alpha * (time - midpoint)) + (
            (1 - rising_ratio) * np.exp(-alpha * midpoint - time / LAG)
        )

    def profile(time):
        q_left = np.exp(-alpha * abs(time - midpoint))
        if time < midpoint:
            slope = alpha
            q_right = rising_response(time)
        else:
            slope = -alpha
            q_right = falling_ratio * q_left + (
                (rising_response(midpoint) - falling_ratio) * np.exp(-(time - midpoint) / LAG)
            )
        flow = q_left * (1 - LAG * slope)
        right_prime = (flow - q_right) / LAG
        population = EXPOSURE * np.array([q_left, q_left, q_right, q_right])
        center_hopping = CENTER_CAP * flow / np.sqrt(q_left * q_right)
        departure = (FLUX[0] + EXPOSURE[0] * slope) * q_left
        arrival = q_right - EXPOSURE[-1] * right_prime
        return population, np.array([1.0, center_hopping, 1.0]), departure, arrival, 0.0

    reserve = 4 * np.exp(-alpha * midpoint)
    return profile, 0.0, duration, reserve, reserve


def run_pulse(caps, pulse):
    profile, start, stop, receiver_seed, source_reserve = pulse
    seed = np.sqrt(np.r_[profile(start)[0], receiver_seed])

    def fluxes(time, _):
        return np.array(profile(time)[2:])

    integrals = solve_ivp(
        fluxes, (start, stop), np.zeros(3),
        dense_output=True, rtol=2e-12, atol=2e-15,
    )
    assert integrals.success
    drain, received, unscaled_main_defect = integrals.y[:, -1]

    def normalized_source(scale):
        initial, _, _ = prepare(scale * seed, LOSS, caps)
        return initial[0] ** 2 - scale**2 * (drain + source_reserve)

    scale = brentq(normalized_source, 0.8 / np.sqrt(drain), 1.2 / np.sqrt(drain))
    initial, prep_duration, prep_peak = prepare(scale * seed, LOSS, caps)

    def hops(time):
        bulk, internal, departure, arrival, _ = profile(time)
        departed, received_so_far, _ = integrals.sol(time)
        source = source_reserve + drain - departed
        receiver = receiver_seed + received_so_far
        assert min(source, receiver, departure, arrival) > 0
        endpoint = np.array([
            departure / (2 * np.sqrt(source * bulk[0])),
            arrival / (2 * np.sqrt(receiver * bulk[-1])),
        ])
        return np.r_[endpoint[0], internal, endpoint[1]]

    def physical_dynamics(time, state):
        hopping = hops(time)
        assert np.all(np.abs(hopping) <= caps + 1e-10), "Hopping cap exceeded"
        return chain_matrix(hopping, LOSS) @ state

    samples = np.array([hops(t) for t in np.linspace(start, stop, 1501)])
    assert np.all(np.max(np.abs(samples), axis=0) <= caps + 1e-10)
    result = solve_ivp(
        physical_dynamics, (start, stop), initial, rtol=5e-12, atol=3e-15,
    )
    assert result.success
    terminal = result.y[:, -1]
    final_population = scale**2 * np.r_[source_reserve, profile(stop)[0], receiver_seed + received]
    assert np.max(np.abs(terminal**2 - final_population)) < 7e-11
    return (
        prep_duration + stop - start, final_population[-1],
        scale**2 * unscaled_main_defect, np.max(np.abs(samples[:, [0, -1]])), prep_peak,
    )


def main():
    relaxed_yield = PAIR_COST**-2
    regimes = [
        ("below", np.ones(5), (60.0, 120.0, 240.0)),
        ("critical", np.array([1.0, 1.0, CENTER_CAP, 1.0, 1.0]), (64.0, 128.0, 256.0)),
        ("above", np.array([1.0, 1.0, 1.3, 1.0, 1.0]), (320.0, 400.0, 480.0)),
    ]
    for label, caps, durations in regimes:
        profile = optimal_profile(LOSS[1:-1], caps)
        optimum = 1 / (1 + profile.sum())
        if label == "below":
            assert optimum < relaxed_yield - 1e-3
        else:
            assert abs(optimum - relaxed_yield) < 2e-11
            assert np.max(np.abs(profile - EXPOSURE)) < 2e-6
        print(f"{label:8s}  central cap {caps[2]:.8f}  optimum {optimum:.10f}")
        gaps = []
        main_defects = []
        for duration in durations:
            if label == "below":
                elapsed, arrival, _, _ = test_transfer(profile, LOSS[1:-1], caps, duration)
                details = ""
            else:
                pulse = critical_profiles(duration) if label == "critical" else slack_profiles(duration)
                elapsed, arrival, main_defect, _, _ = run_pulse(caps, pulse)
                main_defects.append(main_defect)
                details = f"   priced main defect {main_defect:.8e}"
            gap = optimum - arrival
            assert gap > 0
            gaps.append(gap)
            print(f"  elapsed {elapsed:6.0f}   gap {gap:.8e}{details}")
        ratios = np.array(gaps[:-1]) / gaps[1:]
        if label == "below":
            assert np.all((3.6 < ratios) & (ratios < 4.4))
        if label == "critical":
            priced_ratios = np.array(main_defects[:-1]) / main_defects[1:]
            assert np.all((12 < priced_ratios) & (priced_ratios < 20))
            assert np.all(ratios > 12)
        if label == "above":
            assert np.allclose(ratios, np.exp(0.08 * 80 / 2), rtol=0.04)
            assert main_defects == [0, 0, 0]


if __name__ == "__main__":
    main()
