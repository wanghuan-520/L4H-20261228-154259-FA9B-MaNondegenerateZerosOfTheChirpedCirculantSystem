// Independent integer-interval checker for the frozen consecutive-chirp system.
// clang++ -O3 -std=c++17 verify-fixed.cpp -o verify-fixed
// ./verify-fixed cert_sol_n69.npy
#include <algorithm>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <limits>
#include <utility>
#include <stdexcept>
#include <string>
#include <vector>

using Int = std::int64_t;
using Wide = __int128_t;
constexpr int max_h = 37;
constexpr int max_length = max_h * (max_h + 1);
constexpr int max_order = 2 * max_h + 1;
// Bound dense-array indexing, augmented inversion indexing and the
// unreduced chirp exponent before performing them with int operands.
static_assert(2LL * max_length * max_length <= std::numeric_limits<int>::max());
static_assert(1LL * max_length * max_order <= std::numeric_limits<int>::max());
static_assert(1LL * (max_order + max_h) * (max_h + 1) *
                  (max_order - 1) * (max_order - 1) <= std::numeric_limits<int>::max());
constexpr int scale_bits = 61;
constexpr int inverse_bits = 40;
constexpr Int scale = Int{1} << scale_bits;
constexpr Int inverse_scale = Int{1} << inverse_bits;

void require(bool condition, const char* message) {
    if (!condition) throw std::runtime_error(message);
}

Wide floor_div(Wide numerator, Int denominator) {
    return numerator / denominator - (numerator % denominator < 0);
}

Wide ceil_div(Wide numerator, Int denominator) {
    return -floor_div(-numerator, denominator);
}

Int checked_int(Wide value) {
    require(value >= std::numeric_limits<Int>::min() &&
            value <= std::numeric_limits<Int>::max(), "fixed-point endpoint out of range");
    return static_cast<Int>(value);
}

std::string decimal(Wide value) {
    require(value >= 0, "expected a nonnegative bound");
    std::string digits;
    do {
        digits.push_back(char('0' + value % 10));
        value /= 10;
    } while (value != 0);
    std::reverse(digits.begin(), digits.end());
    return digits;
}

struct Interval {
    // The real interval is [lo / scale, hi / scale].
    Int lo = 0;
    Int hi = 0;

    Interval operator+(Interval other) const {
        return {checked_int(Wide(lo) + other.lo), checked_int(Wide(hi) + other.hi)};
    }
    Interval operator-() const { return {checked_int(-Wide(hi)), checked_int(-Wide(lo))}; }
    Interval operator-(Interval other) const { return *this + (-other); }

    Interval operator*(Interval other) const {
        const auto [least, greatest] = std::minmax({
            Wide(lo) * other.lo, Wide(lo) * other.hi,
            Wide(hi) * other.lo, Wide(hi) * other.hi
        });
        return {checked_int(floor_div(least, scale)), checked_int(ceil_div(greatest, scale))};
    }

    Interval divide(Int divisor) const {
        return {Int(floor_div(lo, divisor)), Int(ceil_div(hi, divisor))};
    }
};

constexpr Interval one{scale, scale};

struct Complex {
    Interval re;
    Interval im;

    Complex operator+(Complex other) const { return {re + other.re, im + other.im}; }
    Complex operator*(Complex other) const {
        return {re * other.re - im * other.im, re * other.im + im * other.re};
    }
    Complex times(Interval factor) const { return {re * factor, im * factor}; }
    Complex conjugate() const { return {re, -im}; }
    Complex times_i() const { return {-im, re}; }
};

Interval arctangent(Int denominator) {
    const Interval argument = one.divide(denominator);
    Interval term = argument;
    Interval total{};
    for (Int k = 0; k < 24; ++k) {
        const Interval summand = term.divide(2 * k + 1);
        total = total + (k % 2 == 0 ? summand : -summand);
        term = term.divide(denominator * denominator);
    }
    // The alternating tail has magnitude <= (1/5)^49 / 49 < 2^-61.
    return total + Interval{-1, 1};
}

Complex exponential(Interval reduced_phase, int squarings) {
    require(reduced_phase.lo >= -scale && reduced_phase.hi <= scale,
            "Taylor argument outside [-1,1]");
    Complex total{one, {}};
    Complex term = total;
    for (Int k = 1; k <= 20; ++k) {
        term = term.times_i().times(reduced_phase);
        term = {term.re.divide(k), term.im.divide(k)};
        total = total + term;
    }
    // For |phase| <= 1, the omitted series has modulus <= 2/21! < 2^-61.
    total = total + Complex{{-1, 1}, {-1, 1}};
    for (int k = 0; k < squarings; ++k) total = total * total;
    return total;
}

struct WideInterval {
    Wide lo;
    Wide hi;
};

constexpr int phase_bits = 96;
constexpr Wide phase_scale = Wide{1} << phase_bits;

WideInterval arctangent_wide(Int denominator) {
    WideInterval term{phase_scale / denominator, ceil_div(phase_scale, denominator)};
    WideInterval total{0, 0};
    for (Int k = 0; k < 32; ++k) {
        const Wide lo = floor_div(term.lo, 2 * k + 1);
        const Wide hi = ceil_div(term.hi, 2 * k + 1);
        total.lo += k % 2 == 0 ? lo : -hi;
        total.hi += k % 2 == 0 ? hi : -lo;
        term = {floor_div(term.lo, denominator * denominator),
                ceil_div(term.hi, denominator * denominator)};
    }
    // The alternating remainder is bounded by 5^-65 / 65 < 2^-96.
    return {total.lo - 1, total.hi + 1};
}

WideInterval half_pi() {
    const WideInterval a = arctangent_wide(5);
    const WideInterval b = arctangent_wide(239);
    return {8 * a.lo - 2 * b.hi, 8 * a.hi - 2 * b.lo};
}

Complex phase_exponential(WideInterval phase, WideInterval pi_half) {
    const Wide abs_midpoint = phase.lo < 0 ? -phase.lo : phase.lo;
    const Wide count = (abs_midpoint + pi_half.lo / 2) / pi_half.lo;
    const Wide quarter_turns = phase.lo < 0 ? -count : count;
    const Wide lo = phase.lo - quarter_turns * (quarter_turns < 0 ? pi_half.lo : pi_half.hi);
    const Wide hi = phase.hi - quarter_turns * (quarter_turns < 0 ? pi_half.hi : pi_half.lo);
    constexpr Int divisor = Int{1} << (phase_bits - scale_bits);
    Complex value = exponential({checked_int(floor_div(lo, divisor)),
                                 checked_int(ceil_div(hi, divisor))}, 0);
    const int rotation = int((quarter_turns % 4 + 4) % 4);
    for (int k = 0; k < rotation; ++k) value = value.times_i();
    return value;
}

std::vector<Complex> read_phases(const std::string& path) {
    std::ifstream input(path, std::ios::binary);
    std::string prefix(10, '\0');
    input.read(prefix.data(), prefix.size());
    require(input && prefix.substr(0, 8) == std::string("\x93NUMPY\x01\x00", 8),
            "requires a version 1.0 NPY array");
    const int header_length = std::uint8_t(prefix[8]) + 256 * std::uint8_t(prefix[9]);
    std::string header(header_length, '\0');
    input.read(header.data(), header.size());
    const std::string expected = "{'descr': '<f8', 'fortran_order': False, 'shape': (";
    require(input && header.compare(0, expected.size(), expected) == 0,
            "requires a one-dimensional little-endian binary64 array");
    std::size_t digits = 0;
    const int length = std::stoi(header.substr(expected.size()), &digits);
    require(length > 0 && length <= max_length && header.substr(expected.size() + digits, 5) == ",), }",
            "invalid or unsupported NPY length");
    std::vector<Complex> phases;
    const WideInterval pi_half = half_pi();
    for (int k = 0; k < length; ++k) {
        std::uint64_t bits = 0;
        for (int b = 0; b < 8; ++b) {
            const int byte = input.get();
            require(byte != EOF, "truncated phase array");
            bits |= std::uint64_t(byte) << (8 * b);
        }
        const int exponent = (bits >> 52) & 2047;
        require(exponent <= 1032, "phase outside (-1024,1024)");
        const auto fraction = bits & ((std::uint64_t{1} << 52) - 1);
        const Int significand = Int(fraction) + (exponent == 0 ? 0 : (Int{1} << 52));
        // Convert the exact binary64 value to outward scaled endpoints.
        const int shift = std::max(1, exponent) - 1023 - 52 + phase_bits;
        WideInterval phase;
        if (shift >= 0) {
            const Wide point = Wide(significand) << shift;
            phase = {point, point};
        } else if (shift <= -53) {
            phase = {0, Int(significand != 0)};
        } else {
            const Int divisor = Int{1} << -shift;
            phase = {Int(floor_div(significand, divisor)), Int(ceil_div(significand, divisor))};
        }
        if (bits >> 63) phase = {-phase.hi, -phase.lo};
        phases.push_back(phase_exponential(phase, pi_half));
    }
    require(input.get() == EOF, "unexpected trailing bytes in phase array");
    return phases;
}

struct Pair {
    int i;
    int j;
};

struct Evaluation {
    std::vector<Interval> values;
    std::vector<Interval> jacobian;
    std::vector<Pair> active_rows;
};

Evaluation evaluate(const std::vector<Complex>& phases, int h) {
    const int rows = h + 1;
    const int n = 2 * h + 1;
    const int length = rows * h;
    const Interval atan5 = arctangent(5);
    const Interval atan239 = arctangent(239);
    // Apply Machin's identity after division by 16 to keep scaled integers small.
    const Interval pi_over_16 = atan5 - atan239.divide(4);
    std::vector<Complex> roots(n);
    for (int s = 0; s < n; ++s) {
        const Wide multiplier = 2 * s;
        roots[s] = exponential(
            {checked_int(floor_div(pi_over_16.lo * multiplier, n)),
             checked_int(ceil_div(pi_over_16.hi * multiplier, n))}, 4);
    }
    std::vector<Interval> cosines(h * n);
    for (int r = 0; r < h; ++r) {
        for (int d = 0; d < n; ++d) {
            const int s = (r + 1) * d % n;
            cosines[r * n + d] = (roots[s].re + roots[(n - s) % n].re).divide(n);
        }
    }
    std::vector<Complex> kernels(rows * n), partials(length * n);
    for (int i = 0; i < rows; ++i) {
        for (int d = 0; d < n; ++d) kernels[i * n + d] = {one.divide(n), {}};
        for (int r = 0; r < h; ++r) {
            const Complex phase = phases[i * h + r];
            for (int d = 0; d < n; ++d) {
                const Complex term = phase.times(cosines[r * n + d]);
                kernels[i * n + d] = kernels[i * n + d] + term;
                partials[(i * h + r) * n + d] = term.times_i();
            }
        }
    }
    Evaluation result{{}, std::vector<Interval>(length * length), {}};
    for (int i = 0; i < rows; ++i) {
        for (int j = i + 1; j < rows; ++j) {
            std::vector<Complex> left(n), right(n);
            Complex value{};
            for (int d = 0; d < n; ++d) {
                const Complex weight = roots[(n + i - j) * rows * d * d % n];
                left[d] = weight * kernels[j * n + d].conjugate();
                right[d] = weight * kernels[i * n + d];
                value = value + left[d] * kernels[i * n + d];
            }
            const int row = int(result.values.size());
            result.values.insert(result.values.end(), {value.re, value.im});
            result.active_rows.insert(result.active_rows.end(), {{i, j}, {i, j}});
            for (int r = 0; r < h; ++r) {
                const int first = i * h + r;
                const int second = j * h + r;
                Complex a{}, b{};
                for (int d = 0; d < n; ++d) {
                    a = a + left[d] * partials[first * n + d];
                    b = b + right[d] * partials[second * n + d].conjugate();
                }
                result.jacobian[row * length + first] = a.re;
                result.jacobian[(row + 1) * length + first] = a.im;
                result.jacobian[row * length + second] = b.re;
                result.jacobian[(row + 1) * length + second] = b.im;
            }
        }
    }
    return result;
}

// Only proposes Y. Every subsequent acceptance test is exact integer arithmetic.
std::vector<Int> propose_inverse(const std::vector<Interval>& jacobian, int length) {
    const int width = 2 * length;
    std::vector<double> work(length * width);
    for (int i = 0; i < length; ++i) {
        for (int j = 0; j < length; ++j) {
            const Interval entry = jacobian[i * length + j];
            work[i * width + j] = (double(entry.lo) + double(entry.hi)) / (2.0 * scale);
        }
        work[i * width + length + i] = 1;
    }
    for (int j = 0; j < length; ++j) {
        int pivot = j;
        for (int i = j + 1; i < length; ++i) {
            if (std::abs(work[i * width + j]) > std::abs(work[pivot * width + j])) pivot = i;
        }
        double* basis = &work[j * width];
        if (pivot != j) std::swap_ranges(basis, basis + width, &work[pivot * width]);
        const double diagonal = basis[j];
        require(std::isfinite(diagonal) && diagonal != 0, "could not propose an inverse");
        for (int k = j; k < width; ++k) basis[k] /= diagonal;
        for (int i = 0; i < length; ++i) {
            if (i == j) continue;
            double* row = &work[i * width];
            const double factor = row[j];
            for (int k = j + 1; k < width; ++k) row[k] -= factor * basis[k];
            row[j] = 0;
        }
    }
    std::vector<Int> inverse;
    inverse.reserve(length * length);
    for (int i = 0; i < length; ++i) {
        for (int j = 0; j < length; ++j) {
            const double value = work[i * width + length + j];
            require(std::isfinite(value) && std::abs(value) < 16384,
                    "proposed preconditioner entry exceeds supported magnitude");
            inverse.push_back(std::llround(value * inverse_scale));
        }
    }
    return inverse;
}

struct Product {
    // The common denominator of these accumulated products is scale * inverse_scale.
    Wide lo = 0;
    Wide hi = 0;

    void add(Int coefficient, Interval value) {
        lo += Wide(coefficient) * (coefficient >= 0 ? value.lo : value.hi);
        hi += Wide(coefficient) * (coefficient >= 0 ? value.hi : value.lo);
    }
};

int main(int argc, char** argv) {
    try {
        require(argc == 2, "usage: verify-fixed center.npy");
        const std::vector<Complex> phases = read_phases(argv[1]);
        const int length = int(phases.size());
        int h = 1;
        while (h * (h + 1) < length) ++h;
        require(h * (h + 1) == length, "phase count is not h*(h+1)");
        const auto evaluated = evaluate(phases, h);
        std::cerr << "n=" << 2 * h + 1 << ", N=" << length << ", integer intervals evaluated\n";
        const auto reasonable_endpoint = [](Interval interval) {
            return interval.lo >= -2 * scale && interval.hi <= 2 * scale;
        };
        require(std::all_of(evaluated.values.begin(), evaluated.values.end(), reasonable_endpoint) &&
                std::all_of(evaluated.jacobian.begin(), evaluated.jacobian.end(), reasonable_endpoint),
                "center enclosure exceeds supported magnitude");
        const auto inverse = propose_inverse(evaluated.jacobian, length);

        const Wide denominator = Wide(scale) * inverse_scale;
        Wide residual_max = 0, error_max = 0, inverse_max = 0;
        for (int i = 0; i < length; ++i) {
            Wide inverse_row = 0;
            for (int k = 0; k < length; ++k) inverse_row += std::abs(inverse[i * length + k]);
            require(inverse_row <= (Wide{1} << 60), "preconditioner row exceeds supported magnitude");
            // Each product sum has magnitude <= 2^122. The row-error sum
            // below has its own guard before adding the next term.
            Product residual;
            std::vector<Product> entries(length);
            for (int k = 0; k < length; ++k) {
                const Int coefficient = inverse[i * length + k];
                residual.add(coefficient, evaluated.values[k]);
                const Pair block = evaluated.active_rows[k];
                for (int r = 0; r < h; ++r) {
                    const int a = block.i * h + r;
                    const int b = block.j * h + r;
                    entries[a].add(coefficient, evaluated.jacobian[k * length + a]);
                    entries[b].add(coefficient, evaluated.jacobian[k * length + b]);
                }
            }
            Wide error_row = 0;
            for (int j = 0; j < length; ++j) {
                const Wide identity = i == j ? denominator : 0;
                require(error_row <= (Wide{1} << 125), "error row exceeds supported magnitude");
                error_row += std::max(identity - entries[j].lo, entries[j].hi - identity);
            }
            residual_max = std::max(residual_max, std::max(-residual.lo, residual.hi));
            error_max = std::max(error_max, error_row);
            inverse_max = std::max(inverse_max, inverse_row);
        }

        // First round each upper bound upward onto a dyadic grid. This keeps
        // the final displacement comparison within signed 128-bit arithmetic.
        constexpr int grid_bits = 50;
        constexpr Int grid = Int{1} << grid_bits;
        constexpr Int product_grid_divisor = Int{1} << (scale_bits + inverse_bits - grid_bits);
        const Wide residual_bound = ceil_div(residual_max, product_grid_divisor);
        const Wide error_bound = ceil_div(error_max, product_grid_divisor);
        const Wide inverse_bound = inverse_max * (grid / inverse_scale);
        constexpr Int radius_denominator = 1000000000;
        const Wide contraction_bound = error_bound + ceil_div(4 * inverse_bound, radius_denominator);
        const Wide displacement_bound =
            residual_bound + ceil_div(contraction_bound, radius_denominator);
        std::cout << "grid " << grid << " (integers below are numerators)\n"
                  << "center shift <= " << decimal(residual_bound) << '\n'
                  << "center derivative error <= " << decimal(error_bound) << '\n'
                  << "preconditioner norm <= " << decimal(inverse_bound) << '\n'
                  << "contraction <= " << decimal(contraction_bound) << '\n'
                  << "displacement <= " << decimal(displacement_bound) << '\n'
                  << "radius = 1/" << radius_denominator << std::endl;
        require(contraction_bound < grid && displacement_bound <= (grid - 1) / radius_denominator,
                "contraction and box inclusion were not both certified");
        std::cout << "CERTIFIED unique zero and nonsingular derivative throughout the box\n";
    } catch (const std::exception& error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
