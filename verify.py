"""Finite diagnostics for the log-concave sampling bounds (standard library only)."""

import argparse
import math
import random
import time
from fractions import Fraction


def require(condition, message):
    if not condition:
        raise AssertionError(message)


def close(actual, expected, tolerance=1e-10):
    require(math.isclose(actual, expected, rel_tol=tolerance, abs_tol=tolerance),
            f"{actual!r} != {expected!r}")


def rotate(vector, inverse=False):
    values = list(vector)
    if not values or len(values) & (len(values) - 1):
        raise ValueError("rotate requires a positive power-of-two length")
    stride = len(values) // 2 if inverse else 1
    while 0 < stride < len(values):
        for start in range(0, len(values), 2 * stride):
            for index in range(start, start + stride):
                left, right = values[index], values[index + stride]
                values[index] = (left + right) / math.sqrt(2)
                values[index + stride] = (left - right) / math.sqrt(2)
        stride = stride // 2 if inverse else 2 * stride
    return values


def valid_frame_curvature(signs, phases, amplitude):
    eigenvalues = [1.5 + amplitude * sign * math.cos(phase)
                   for sign, phase in zip(signs, phases)]
    return 1 < min(eigenvalues) <= max(eigenvalues) < 2


def frame_stress(seconds):
    start = time.monotonic()
    generator = random.Random(2048)
    cases = 0
    while cases < 24 or time.monotonic() - start < seconds:
        for dimension in (32, 128, 512):
            position = [generator.gauss(0, 1) for _ in range(dimension)]
            signs = [generator.choice((-1, 1)) for _ in position]
            frequency = dimension ** 0.125
            phases = [frequency * value for value in rotate(position)]
            require(valid_frame_curvature(signs, phases, 0.49), "frame curvature")
            correction = rotate([0.49 * sign * math.sin(phase) / frequency
                                 for sign, phase in zip(signs, phases)], inverse=True)
            gradient = [1.5 * value + offset for value, offset in zip(position, correction)]
            observed = rotate([entry - 1.5 * value for entry, value in zip(gradient, position)])
            recovered = [math.copysign(1, entry * math.sin(phase))
                         for entry, phase in zip(observed, phases)]
            require(signs == recovered, "one-query sign recovery")
            cases += 1
    require(valid_frame_curvature((1, -1), (0, 0), 0.49), "zero-phase curvature")
    require(not valid_frame_curvature((1, -1), (0, 0), 0.51),
            "curvature check accepted an oversized perturbation")
    print(f"PASS rotated signs: {cases} cases, d=32,128,512; full leakage")


class Jet:
    def __init__(self, value, first=0.0, second=0.0):
        self.value, self.first, self.second = value, first, second

    def __add__(self, other):
        if not isinstance(other, Jet):
            other = Jet(other)
        return Jet(self.value + other.value, self.first + other.first,
                   self.second + other.second)

    __radd__ = __add__

    def __mul__(self, other):
        if not isinstance(other, Jet):
            other = Jet(other)
        return Jet(self.value * other.value,
                   self.value * other.first + self.first * other.value,
                   self.value * other.second + 2 * self.first * other.first
                   + self.second * other.value)

    __rmul__ = __mul__

    def power(self, exponent):
        value = self.value
        return Jet(value ** exponent, exponent * value ** (exponent - 1) * self.first,
                   exponent * value ** (exponent - 1) * self.second
                   + exponent * (exponent - 1) * value ** (exponent - 2) * self.first ** 2)


def step(argument):
    if argument.value <= 0:
        return Jet(0)
    if argument.value >= 1:
        return Jet(1)
    return argument.power(3) * (10 + argument * (-15 + 6 * argument))


def gated_jet(radius, cosine, direction, dimension, load):
    sine = math.sqrt(1 - cosine ** 2)
    base = (radius * cosine, radius * sine, 0.0)
    point = [Jet(value, slope / math.sqrt(dimension)) for value, slope in zip(base, direction)]
    squared = sum(value * value for value in point)
    potential = 0.75 * squared
    if 0.6 < radius < 1.1:
        radial = squared.power(0.5)
        scale = radial.power(-1)
        first = (point[0] * scale).power(4)
        second = (point[1] * scale).power(4)
        outer = step(10 * (radial + (-0.6))) * step(10 * (1.1 + (-1) * radial))
        inner = step(20 * (radial + (-0.7))) * step(20 * (0.95 + (-1) * radial))
        witness = 2 * first + (-1) * first * first
        gate = inner * step(4 * (witness + (-0.5)))
        potential = potential + 1e-7 * outer * (first + first * first + load * gate * second)
    return dimension * potential


def gated_curvature():
    def product_bound(factors):
        return factors * 32000 + factors * (factors - 1) * 108 ** 2

    certificate = 1e-7 * (2 * product_bound(3) + product_bound(6))
    require(certificate < 0.09, "curvature safety margin")
    axes = [(1, 0, 0), (0, 1, 0), (0, 0, 1)]
    for radius in (0.0, 1e-250):
        jet = gated_jet(radius, 1.0, axes[0], 32, 1)
        close(jet.value, 0.75 * 32 * radius ** 2)
        require(math.isclose(jet.first, 1.5 * math.sqrt(32) * radius), "near-origin slope")
        close(jet.second, 1.5)
    diagonal = (math.sqrt(0.5), math.sqrt(0.5), 0)
    smallest, largest = 2, 1
    for dimension in (32, 128, 512):
        for index in range(57, 114):
            radius = index / 100
            for cosine in (0, 0.25, 0.7, 0.74, 0.77, 0.8, 0.83, 0.86, 0.92, 0.98, 1):
                pure, mixed, outside, along = [gated_jet(radius, cosine, axis, dimension, 1)
                                               for axis in axes + [diagonal]]
                mean = (pure.second + mixed.second) / 2
                spread = math.hypot((pure.second - mixed.second) / 2, along.second - mean)
                smallest = min(smallest, mean - spread, outside.second)
                largest = max(largest, mean + spread, outside.second)
                if cosine <= 0.7 or radius < 0.7 or radius > 0.95:
                    inactive = gated_jet(radius, cosine, axes[0], dimension, -1)
                    require(vars(inactive) == vars(pure), "inactive gate leaks")
    require(1 < 1.5 - certificate <= smallest < 1.5 < largest <= 1.5 + certificate < 2,
            "gated Hessian spectrum")
    require(gated_jet(0.8, 0.9, axes[0], 32, 1).value !=
            gated_jet(0.8, 0.9, axes[0], 32, -1).value, "active gate failed to change the value")
    print(f"PASS origin, radius 1e-250 and gated shell: spectral range [{smallest:.8f}, {largest:.8f}]")


def flat_filter():
    power, scale = 64, 4
    count = power * scale ** 6
    offset = 1 / (power * scale ** 2)
    pole = 1 + offset
    previous, current = 0.0, math.exp(-1 / (power * pole))
    coefficients = []
    for index in range(count - power + 1):
        coefficients.append(current)
        following = ((2 * pole * index - 1 / power) * current - (index - 1) * previous)
        previous, current = current, following / ((index + 1) * pole ** 2)
    integral = math.fsum(value / (power + index) for index, value in enumerate(coefficients))
    require(0.1 < power * integral < 1, "normalizer")
    for argument in (0.5, 1 - 1 / power, 1 - offset / 2, 1.0):
        value = 0
        for coefficient in reversed(coefficients):
            value = value * argument + coefficient
        observed = value * argument ** (power - 1) / integral
        exact = argument ** (power - 1) * math.exp(-1 / (power * (pole - argument))) / integral
        close(observed, exact, 2e-7)
        require(observed > 1 if argument == 1 - 1 / power else abs(observed) < 0.01,
                "annular localization")
    require(math.fsum(map(abs, coefficients)) / integral > 100, "unsigned negative control")
    print("PASS flat derivative: Taylor recurrence, both ends and interior")


def dot(left, right):
    return sum(first * second for first, second in zip(left, right))


def line(parameter):
    return ((1 - parameter ** 2) / (1 + parameter ** 2), 2 * parameter / (1 + parameter ** 2))


def bernstein_trace():
    degree = 12
    polynomial = {1: 4, 3: -4, degree: Fraction(1, 1000000)}
    bernstein = [sum(Fraction(math.comb(index, power), math.comb(degree, power)) * coefficient
                     for power, coefficient in polynomial.items() if power <= index)
                 for index in range(degree + 1)]
    base = Fraction(1, 3)
    for gap in (Fraction(1, 10), Fraction(1, 10 ** 20)):
        vectors = [line(base), line(base + gap), line(base + 2 * gap)]
        weights = [1 / gap ** 2, -2 / gap ** 2, 1 / gap ** 2]
        direct = transformed = Fraction(0)
        gram = [[dot(left, right) for right in vectors] for left in vectors]
        for vector, weight in zip(vectors, weights):
            overlap = vector[0]
            squared = overlap ** 2
            direct += weight * overlap * sum(value * squared ** power
                                             for power, value in polynomial.items())
            transformed += weight * overlap * sum(value * math.comb(degree, index)
                                                  * squared ** index * (1 - squared) ** (degree - index)
                                                  for index, value in enumerate(bernstein))
        require(direct == transformed and direct != 0, "Bernstein trace mismatch")
        placement = sum(weights[row] * weights[col] * gram[row][col] ** (2 * degree + 1)
                        for row in range(3) for col in range(3))
        contracted = sum(weights[row] * weights[col] * vectors[row][0] * vectors[col][0]
                         * gram[row][col] ** (2 * degree) for row in range(3) for col in range(3))
        require(0 <= contracted <= placement, "private-slot contraction")
        require(direct ** 2 <= 3 * max(map(abs, bernstein)) ** 2 * contracted, "rank bound")
    print("PASS exact Bernstein trace and private-slot bound, down to gap 1e-20")


def span_stress():
    degree = 6000
    binomial = 1
    total = 0
    unrestricted = 0
    for index in range(degree + 1):
        offset = 2 * index - degree
        contribution = binomial * offset ** 2
        unrestricted += contribution
        if 5 * abs(offset) > degree:
            total += contribution
        binomial = binomial * (degree - index) // (index + 1)
    require(unrestricted == degree * 2 ** degree, "tangent normalization")
    norm_squared = Fraction(total, degree * 2 ** degree)
    require(0 < norm_squared < Fraction(1, 10 ** 40), "coincident-pair derivative tail")
    for depth in (1, 2, 5, 10):
        inner = [32 ** level for level in range(depth)]
        leaves = [0]
        for separation in inner:
            require(max(leaves) * 2 < separation, "overlapping subtrees")
            leaves += [position + separation for position in leaves]
        require(len(set(leaves)) == 2 ** depth, "binary charging")
    print("PASS near-coincidence count tails and disjoint witness trees")


def warm_test():
    threshold = 0.85
    density_zero = math.sqrt(2 / math.pi)
    normal_mass = math.erf(threshold / math.sqrt(2))
    bound = 0.75 ** 2 * density_zero * (threshold ** 3 / 3 - threshold ** 5 / 60)
    require(math.erfc(0.9 / math.sqrt(2)) > 1 / 3, "warm conditioning mass")
    require(normal_mass > 0.60 and bound > 1 / 16, "TV or W2 test lacks slack")
    print(f"PASS warm test: mass {normal_mass:.6f}, W2 lower test {math.sqrt(bound):.6f}")


def gaussian_transport():
    for dimension in (32, 128, 512):
        for index in range(dimension):
            curvature = 1.01 + 0.98 * index / (dimension - 1)
            require(1 < curvature < 2, "quadratic curvature")
            step_size = 0.04
            linear = (index % 7 - 3) * 0.7
            scale = 0.65
            slope = curvature * step_size
            variance = 1 / (1 + slope * scale ** 2)
            mean = -scale * linear * variance
            endpoint = 0.93
            endpoint_variance = 1 + endpoint ** 2 * (variance - 1)
            kernel = endpoint * slope * scale * variance
            close(kernel / endpoint_variance,
                  endpoint * slope * scale / (1 + slope * scale ** 2 * (1 - endpoint ** 2)))
            subdivisions = 128
            integral = 0.0
            for node in range(subdivisions + 1):
                time_point = endpoint * node / subdivisions
                marginal = 1 + time_point ** 2 * (variance - 1)
                conditional_slope = slope * scale / (1 + slope * scale ** 2 * (1 - time_point ** 2))
                jacobian = math.sqrt(endpoint_variance / marginal)
                weight = 1 if node in (0, subdivisions) else 2 if node % 2 == 0 else 4
                integral += weight * jacobian * conditional_slope
            close(integral * endpoint / (3 * subdivisions), kernel)
            noise = 0.8
            rate = kernel / (noise * math.sqrt(endpoint_variance))
            close(math.cos(rate) ** 2 + math.sin(rate) ** 2, 1)
            initial, momentum = 0.75, -0.5
            end_momentum = math.sin(rate) * initial + math.cos(rate) * momentum
            observation = linear + slope * scale * mean
            path_mean = observation + kernel / math.sqrt(endpoint_variance) * (
                initial * math.sin(rate) + momentum * (math.cos(rate) - 1)) / rate
            close(noise * momentum + path_mean, observation + noise * end_momentum)
            posterior_variance = 1 / (1 + curvature * step_size)
            invariant = posterior_variance ** 2 * (1 / curvature + step_size)
            invariant += step_size * posterior_variance
            close(invariant, 1 / curvature)
    print("PASS Gaussian transport, stationary path identity, proximal invariance")


def noncommuting_transport():
    variances = (0.8, 1.25)
    offset = (0.4, -0.43)
    endpoint = 0.9

    def mixture_field(rho, position):
        inverse = [1 / (1 + rho ** 2 * (variance - 1)) for variance in variances]
        slopes = [(1 - variance) * scale for variance, scale in zip(variances, inverse)]
        axis = [value * scale for value, scale in zip(offset, inverse)]
        sign = math.tanh(rho * dot(axis, position))
        mean = [rho * slope * value - sign * entry
                for slope, value, entry in zip(slopes, position, axis)]
        jet = [[int(row == col) * slopes[row] - (1 - sign ** 2) * first * second
                for col, second in enumerate(axis)] for row, first in enumerate(axis)]
        return mean, jet

    def backward_derivative(rho, state):
        mean, jet = mixture_field(rho, state[:2])
        jacobian = (state[2:4], state[4:6])
        product = [dot(row, column) for row in jacobian for column in zip(*jet)]
        return ([-value for value in mean] + [rho * value for value in product]
                + [-value for value in product])

    def kernel_transpose(position):
        state = list(position) + [1, 0, 0, 1, 0, 0, 0, 0]
        steps = 64
        step = -endpoint / steps
        for index in range(steps):
            rho = endpoint + index * step
            stages = []
            slope = [0.0] * len(state)
            for fraction in (0, 0.5, 0.5, 1):
                probe = [value + fraction * step * delta for value, delta in zip(state, slope)]
                slope = backward_derivative(rho + fraction * step, probe)
                stages.append(slope)
            state = [value + step * dot((1, 2, 2, 1), column) / 6
                     for value, column in zip(state, zip(*stages))]
        return state[6:8], state[8:10]

    def kernel(position):
        return tuple(zip(*kernel_transpose(position)))

    def divergence_error(matrix):
        point = (1.2, -0.7)
        mean, _ = mixture_field(endpoint, point)
        score = [value + endpoint * entry for value, entry in zip(point, mean)]
        divergence = [dot(row, score) for row in matrix(point)]
        delta = 1e-5
        for slot in range(2):
            left, right = list(point), list(point)
            left[slot] -= delta
            right[slot] += delta
            lower, upper = matrix(left), matrix(right)
            for row in range(2):
                divergence[row] -= (upper[row][slot] - lower[row][slot]) / (2 * delta)
        return max(abs(value - target) for value, target in zip(divergence, mean))

    error = divergence_error(kernel)
    transposed_error = divergence_error(kernel_transpose)
    require(error < 2e-8, "noncommuting transport divergence")
    require(transposed_error > 1e-5, "divergence check missed the wrong transpose")
    print(f"PASS mixture transport: divergence error {error:.2g}, wrong transpose {transposed_error:.2g}")


def restores_covariance(transform, shift):
    return all(abs(dot(transform[row], transform[col]) + first * second - int(row == col)) < 1e-10
               for row, first in enumerate(shift) for col, second in enumerate(shift))


def absorption_and_ledger():
    shift = [0.2, -0.35, 0.25, 0.15]
    squared = dot(shift, shift)
    constant = 1 / (1 + math.sqrt(1 - squared))
    identity = [[int(row == col) for col in range(len(shift))] for row in range(len(shift))]
    transform = [[identity[row][col] - constant * first * second
                  for col, second in enumerate(shift)] for row, first in enumerate(shift)]
    require(restores_covariance(transform, shift), "seed covariance")
    require(not restores_covariance(identity, shift), "covariance check accepted the identity transform")
    for row, first in enumerate(shift):
        close(dot(transform[row], shift) / math.sqrt(1 - squared), first)
    for radius in (0.05, 0.2, 0.4):
        endpoint = math.sqrt(1 - radius * radius)
        close(endpoint + radius ** 2 / endpoint, 1 / endpoint)
        close(1 - endpoint / endpoint, 0)
        sample_endpoint = 1 / math.sqrt(1 + radius ** 2 / 4)
        for index in range(201):
            rho = endpoint * index / 200
            ratio = (1 - rho * math.cos(radius ** 4) / endpoint) / math.sqrt(1 - rho ** 2)
            sample_rho = sample_endpoint * index / 200
            sample_ratio = (1 - sample_rho * sample_endpoint) / math.sqrt(1 - sample_rho ** 2)
            require(max(abs(ratio), abs(sample_ratio)) < 2, "shift amplification")
    multiplier = 10 ** 6
    for log_dimension in (90, 150, 300, 450):
        size = math.exp(log_dimension)
        order = math.floor((size / log_dimension) ** (1 / 3))
        smoothing = order * log_dimension
        budget = multiplier * order ** 2 * log_dimension
        total_debits = 512 * size / budget + math.ceil(2000 * size / budget)
        require(budget / 2 - 10 * total_debits * smoothing > budget / 3, "label exhaustion")
        require((size / budget) * log_dimension < 2 * smoothing / multiplier, "shift scale")
        require((size / smoothing) * log_dimension < 2 * budget / multiplier, "cost scale")
        require(budget < 0.01 * size, "non-subpolynomial parameters")
    print("PASS covariance absorption, zero shift and logarithmic budget tests")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seconds", type=float, default=0.0, help="minimum duration of frame stress")
    options = parser.parse_args()
    require(math.isfinite(options.seconds) and options.seconds >= 0, "invalid duration")
    frame_stress(options.seconds)
    gated_curvature()
    flat_filter()
    bernstein_trace()
    span_stress()
    warm_test()
    gaussian_transport()
    noncommuting_transport()
    absorption_and_ledger()
    print("All finite diagnostics passed. These checks do not certify the asymptotic proofs.")


if __name__ == "__main__":
    main()
