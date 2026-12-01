"""Check the open-chain kernel and linear-deadline scaling with SciPy."""

import math

import numpy as np
from scipy.linalg import expm
from scipy.special import jv


def path_adjacency(site_count):
    offsets = np.ones(site_count - 1)
    return np.diag(offsets, -1) + np.diag(offsets, 1)


def image_amplitude(site_count, argument):
    spacing = site_count + 1

    def kernel(position):
        order = abs(position)
        return (-1j) ** (order % 4) * jv(order, argument)

    # For the tested parameter values, the contour bound makes the omitted
    # orders negligible relative to the retained images.
    return sum(
        kernel(spacing - 2 + 2 * image * spacing) - kernel(spacing + 2 * image * spacing)
        for image in range(-4, 5)
    )


def isolated_pulse(hopping, loss_rate, duration, lossy_index):
    generator = -1j * hopping * path_adjacency(2)
    generator[lossy_index, lossy_index] -= loss_rate / 2
    return expm(duration * generator)


def verify_protocol():
    hopping = 0.9
    loss_rate = 0.8
    load_time, receive_time = 0.17, 0.23
    load = isolated_pulse(1.1, loss_rate, load_time, lossy_index=1)
    receive = isolated_pulse(0.8, loss_rate, receive_time, lossy_index=0)
    pulse_amplitude = load[1, 0] * receive[1, 0]
    pulse_time = load_time + receive_time
    attenuation = math.asinh(loss_rate / (4 * hopping))
    threshold = 1 / (2 * hopping * math.cosh(attenuation))

    print(f"Uniform chain with J={hopping:g}, gamma={loss_rate:g}, tau*={threshold:.10f}")
    for deadline_ratio in (0.5, 1.0, 2.0):
        deadline = deadline_ratio * threshold
        propagation_rate = min(deadline, threshold)
        alpha = math.acosh(1 / (2 * hopping * propagation_rate))
        rate = 2 * (alpha - math.tanh(alpha)) + loss_rate * propagation_rate
        if deadline_ratio >= 1:
            assert abs(rate - 2 * attenuation) < 1e-13
        argument_offset = -2 * hopping * (propagation_rate + pulse_time)
        prefactor = (
            abs(pulse_amplitude) ** 2
            * 16
            * math.cosh(alpha) ** 4
            * math.exp(
                -2 * (alpha - math.tanh(alpha))
                + 2 * argument_offset * math.sinh(alpha)
                + loss_rate * pulse_time
            )
            / (2 * math.pi * math.tanh(alpha))
        )

        print(
            f"  tau/tau* {deadline_ratio:g}, rate {rate:.10f}, "
            f"limiting prefactor {prefactor:.10f}"
        )
        for site_count in (9, 16):
            time = propagation_rate * site_count - pulse_time
            kernel = image_amplitude(site_count, 2 * hopping * time)
            generator = -1j * hopping * path_adjacency(site_count)
            dense_kernel = expm(time * generator)[-1, 0]
            assert abs(kernel - dense_kernel) <= 1e-9 * abs(dense_kernel)

            amplitudes = np.zeros(site_count + 2, dtype=complex)
            amplitudes[0] = 1
            amplitudes[:2] = load @ amplitudes[:2]
            bulk = generator - (loss_rate / 2) * np.eye(site_count)
            amplitudes[1:-1] = expm(time * bulk) @ amplitudes[1:-1]
            amplitudes[-2:] = receive @ amplitudes[-2:]
            expected = pulse_amplitude * kernel * math.exp(-loss_rate * time / 2)
            assert abs(amplitudes[-1] - expected) <= 1e-9 * abs(expected)

        widths = (100, 200, 400) if deadline_ratio < 1 else (100, 400, 1600)
        scaled_yield = None
        for site_count in widths:
            time = propagation_rate * site_count - pulse_time
            kernel = image_amplitude(site_count, 2 * hopping * time)
            log_yield = 2 * math.log(abs(kernel * pulse_amplitude)) - loss_rate * time
            log_bound = (
                -2 * alpha * (site_count - 1)
                + deadline * site_count * max(4 * hopping * math.sinh(alpha) - loss_rate, 0)
            )
            assert log_yield <= log_bound + 1e-10
            scaled_yield = site_count * math.exp(log_yield + site_count * rate)
            print(
                f"    m={site_count:4}, -log(yield)/m={-log_yield / site_count:.10f}, "
                f"scaled yield={scaled_yield:.10f}"
            )
        assert abs(scaled_yield / prefactor - 1) < 0.1


if __name__ == "__main__":
    verify_protocol()
