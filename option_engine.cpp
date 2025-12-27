/**
 * @file option_engine.cpp
 * @brief High-Performance Option Pricing Engine
 * @author Alex Djousse Tedongmene
 * @version 1.0
 * * @details
 * Implements a Multi-Model Option Pricing Engine based on "C++ High Performance" (Sehr & Andrist).
 * * Key Architectural Decisions:
 * - **Data-Oriented Design (Ch. 4):** SoA layouts and flattened vectors for cache locality.
 * - **Zero-Cost Abstractions (Ch. 1):** constexpr and compile-time template composition.
 * - **Algorithms (Ch. 6):** Usage of STL algorithms over raw loops.
 * - **Concurrency (Ch. 11):** Parallel STL execution policies and thread-local storage.
 */

#include <iostream>
#include <vector>
#include <cmath>
#include <algorithm>
#include <numeric>
#include <execution>
#include <random>
#include <optional>
#include <variant>
#include <functional>
#include <iomanip>
#include <stdexcept>
#include <chrono>
#include <fstream>
#include <sstream>
#include <string>

/// @brief Mathematical constant PI
constexpr double PI = 3.14159265358979323846;

/// @brief Inverse square root of 2*PI, precalculated for normal distribution density
constexpr double INV_SQRT_2PI = 0.3989422804014327;

/**
 * @brief Computes the Cumulative Distribution Function (CDF) of the Standard Normal Distribution.
 * * @param x The value to evaluate.
 * @return double The probability that a standard normal variable is less than or equal to x.
 */
[[nodiscard]] double normal_cdf(double x) noexcept {
    return 0.5 * std::erfc(-x * 0.707106781186547524);
}

/// @brief Option type classification
enum class OptionType { Call, Put };

/// @brief Exercise style classification
enum class ExerciseType { European, American };

/// @brief Container for core option parameters.
struct OptionParams {
    double S; ///< Spot Price
    double K; ///< Strike Price
    double T; ///< Time to Maturity (in years)
    double v; ///< Volatility (sigma)
    OptionType type;
    ExerciseType exercise;
};

/**
 * @brief A Data-Oriented implementation of a Yield Curve.
 * * @details
 * Implements a Structure of Arrays (SoA) layout (Ch. 4) for time points and rates.
 * Segregating times from rates improves cache prefetching efficiency during the 
 * binary search phase of the interpolation.
 */
class YieldCurve {
    std::vector<double> times_;
    std::vector<double> rates_;

public:
    /**
     * @brief Constructs the curve and ensures internal storage is sorted.
     * @param points Initializer list of {time, rate} pairs.
     */
    YieldCurve(std::initializer_list<std::pair<double, double>> points) 
        : YieldCurve(std::vector<std::pair<double, double>>(points)) {}

    /**
     * @brief Constructs the curve from a vector of points.
     * @param points Vector of {time, rate} pairs.
     */
    explicit YieldCurve(std::vector<std::pair<double, double>> points) {
        std::sort(points.begin(), points.end());

        times_.reserve(points.size());
        rates_.reserve(points.size());

        for (const auto& [t, r] : points) {
            times_.push_back(t);
            rates_.push_back(r);
        }
    }

    /**
     * @brief Retrieves the zero-coupon rate at time t using linear interpolation.
     * * @details
     * Uses `std::upper_bound` (Ch. 6) for O(log N) lookup complexity.
     * * @param t Time to query.
     * @return double Interpolated interest rate.
     */
    [[nodiscard]] double get_rate(double t) const {
        if (times_.empty()) return 0.0;
        if (t <= times_.front()) return rates_.front();
        if (t >= times_.back()) return rates_.back();

        auto it = std::upper_bound(times_.begin(), times_.end(), t);
        size_t idx = std::distance(times_.begin(), it);
        
        double t1 = times_[idx - 1];
        double t2 = times_[idx];
        double r1 = rates_[idx - 1];
        double r2 = rates_[idx];

        double dt = t2 - t1;
        if (std::abs(dt) < 1e-9) return r1;

        return r1 + (r2 - r1) * (t - t1) / dt;
    }

    /**
     * @brief Calculates the discount factor exp(-r*t).
     */
    [[nodiscard]] double discount_factor(double t) const {
        double r = get_rate(t);
        return std::exp(-r * t);
    }
};

/**
 * @brief Black-Scholes-Merton Analytical Engine.
 * * @details
 * Provides the closed-form solution for European options.
 * Serves as the accuracy benchmark for numerical methods.
 */
struct BlackScholesEngine {
    static constexpr const char* name = "Black-Scholes";

    /**
     * @brief Calculates the option price.
     * @param params Option parameters.
     * @param r Risk-free interest rate.
     * @return double Theoretical price.
     */
    [[nodiscard]] double price(const OptionParams& params, double r) const {
        double d1 = (std::log(params.S / params.K) + (r + 0.5 * params.v * params.v) * params.T) 
                    / (params.v * std::sqrt(params.T));
        double d2 = d1 - params.v * std::sqrt(params.T);

        double df = std::exp(-r * params.T);

        if (params.type == OptionType::Call) {
            return params.S * normal_cdf(d1) - params.K * df * normal_cdf(d2);
        } else {
            return params.K * df * normal_cdf(-d2) - params.S * normal_cdf(-d1);
        }
    }
};

/**
 * @brief Binomial Cox-Ross-Rubinstein (CRR) Engine.
 * * @details
 * Supports American exercise.
 * * **Optimization (Ch. 4):**
 * Utilizes a flattened 1D vector (`std::vector<double>`) instead of a full 2D matrix.
 * This reduces space complexity from O(N^2) to O(N), allowing the working set 
 * to fit comfortably in L1/L2 cache for standard step counts.
 */
struct BinomialEngine {
    static constexpr const char* name = "Binomial (CRR)";
    int steps_;

    explicit BinomialEngine(int steps = 1000) : steps_(steps) {}

    /**
     * @brief Prices the option using backward induction.
     * @param params Option parameters.
     * @param r Risk-free interest rate.
     * @return double Computed price.
     */
    [[nodiscard]] double price(const OptionParams& params, double r) const {
        double dt = params.T / steps_;
        double u = std::exp(params.v * std::sqrt(dt));
        double d = 1.0 / u;
        double p = (std::exp(r * dt) - d) / (u - d);
        double df = std::exp(-r * dt);

        std::vector<double> values(steps_ + 1);

        for (int i = 0; i <= steps_; ++i) {
            double St = params.S * std::pow(u, steps_ - i) * std::pow(d, i);
            values[i] = (params.type == OptionType::Call) 
                        ? std::max(0.0, St - params.K) 
                        : std::max(0.0, params.K - St);
        }

        for (int j = steps_ - 1; j >= 0; --j) {
            for (int i = 0; i <= j; ++i) {
                double continuation_value = df * (p * values[i] + (1.0 - p) * values[i+1]);

                if (params.exercise == ExerciseType::American) {
                    double current_S = params.S * std::pow(u, j - i) * std::pow(d, i);
                    
                    double immediate_exercise = (params.type == OptionType::Call)
                                                ? std::max(0.0, current_S - params.K)
                                                : std::max(0.0, params.K - current_S);
                    
                    values[i] = std::max(continuation_value, immediate_exercise);
                } else {
                    values[i] = continuation_value;
                }
            }
        }

        return values[0];
    }
};

/**
 * @brief Parallel Monte Carlo Engine.
 * * @details
 * Uses parallel STL algorithms (`std::transform_reduce`) with `std::execution::par_unseq` 
 * for SIMD-accelerated multi-core execution (Ch. 10).
 * * **Concurrency Safety (Ch. 11):**
 * Uses `thread_local` random number generators to avoid mutex contention 
 * and false sharing during parallel accumulation.
 */
struct MonteCarloEngine {
    static constexpr const char* name = "Monte Carlo";
    size_t simulations_;

    explicit MonteCarloEngine(size_t simulations = 100000) : simulations_(simulations) {}

    /**
     * @brief Executes the simulation.
     * @param params Option parameters.
     * @param r Risk-free interest rate.
     * @return double Estimated price.
     */
    [[nodiscard]] double price(const OptionParams& params, double r) const {
        const double drift = (r - 0.5 * params.v * params.v) * params.T;
        const double vol_sqrt_T = params.v * std::sqrt(params.T);
        const double df = std::exp(-r * params.T);

        std::vector<size_t> indices(simulations_);
        std::iota(indices.begin(), indices.end(), 0);

        double total_payoff = std::transform_reduce(
            std::execution::par_unseq,
            indices.begin(),
            indices.end(),
            0.0,
            std::plus<>{},
            [&](size_t i) -> double {
                thread_local std::mt19937_64 generator(std::random_device{}() + i); 
                thread_local std::normal_distribution<double> dist(0.0, 1.0);

                double z = dist(generator);
                double St = params.S * std::exp(drift + vol_sqrt_T * z);

                if (params.type == OptionType::Call)
                    return std::max(0.0, St - params.K);
                else
                    return std::max(0.0, params.K - St);
            }
        );

        return df * (total_payoff / static_cast<double>(simulations_));
    }
};

/**
 * @brief Result structure for Greeks sensitivities.
 */
template <typename PricerModel>
struct Greeks {
    double delta; ///< Sensitivity to Spot Price
    double gamma; ///< Sensitivity to Delta (curvature)
    double vega;  ///< Sensitivity to Volatility
    double theta; ///< Sensitivity to Time Decay
    double rho;   ///< Sensitivity to Interest Rate
};

/**
 * @brief Generic Engine for calculating Greeks via Finite Differences.
 * * @details
 * Uses Template Composition (Ch. 8) to accept any pricer model (BSM, Binomial, MC)
 * without incurring `virtual` function dispatch overhead.
 */
template <typename PricerModel>
class GreeksEngine {
    PricerModel pricer_;

public:
    explicit GreeksEngine(PricerModel pricer) : pricer_(std::move(pricer)) {}

    /**
     * @brief Computes Delta, Gamma, Vega, Theta, and Rho by bumping inputs.
     * @param p Option parameters.
     * @param r Risk-free interest rate.
     * @return Greeks<PricerModel> Struct containing calculated sensitivities.
     */
    [[nodiscard]] Greeks<PricerModel> compute(const OptionParams& p, double r) const {
        double dS = p.S * 0.01;
        double dv = p.v * 0.01;
        double dT = 1.0 / 365.0;
        double dr = 0.0001;

        double base_price = pricer_.price(p, r);

        OptionParams p_up = p; p_up.S += dS;
        OptionParams p_dn = p; p_dn.S -= dS;
        double price_up = pricer_.price(p_up, r);
        double price_dn = pricer_.price(p_dn, r);

        double delta = (price_up - price_dn) / (2 * dS);
        double gamma = (price_up - 2 * base_price + price_dn) / (dS * dS);

        OptionParams p_v_up = p; p_v_up.v += dv;
        double vega = (pricer_.price(p_v_up, r) - base_price) / dv;

        OptionParams p_t_dn = p; p_t_dn.T -= dT; 
        double theta = 0.0;
        if (p_t_dn.T > 0) {
             theta = (pricer_.price(p_t_dn, r) - base_price) / dT;
        }

        double rho = (pricer_.price(p, r + dr) - base_price) / dr;

        return {delta, gamma, vega, theta, rho};
    }
};

/**
 * @brief Configuration loader for the Option Engine.
 */
struct Config {
    OptionParams params;
    std::vector<std::pair<double, double>> yield_points;
    int binomial_steps;
    size_t mc_simulations;

    static Config load(const std::string& filename) {
        Config config;
        std::ifstream file(filename);
        if (!file.is_open()) {
            throw std::runtime_error("Could not open config file: " + filename);
        }

        std::string line;
        while (std::getline(file, line)) {
            // Trim leading whitespace
            auto first_not_ws = line.find_first_not_of(" \t\r\n");
            if (first_not_ws == std::string::npos) {
                continue; // Line is all whitespace
            }
            line.erase(0, first_not_ws);

            // Trim trailing whitespace
            auto last_not_ws = line.find_last_not_of(" \t\r\n");
            if (last_not_ws != std::string::npos) {
                line.erase(last_not_ws + 1);
            }
            
            if (line.empty() || line[0] == '#') continue;

            auto delimiter_pos = line.find('=');
            if (delimiter_pos == std::string::npos) continue;

            std::string key = line.substr(0, delimiter_pos);
            std::string value = line.substr(delimiter_pos + 1);

            // Trim key/value
            if (auto p = key.find_last_not_of(" \t"); p != std::string::npos) key.erase(p + 1);
            if (auto p = value.find_first_not_of(" \t"); p != std::string::npos) value.erase(0, p);

            if (key == "S") config.params.S = std::stod(value);
            else if (key == "K") config.params.K = std::stod(value);
            else if (key == "T") config.params.T = std::stod(value);
            else if (key == "v") config.params.v = std::stod(value);
            else if (key == "type") {
                if (value == "Call") config.params.type = OptionType::Call;
                else if (value == "Put") config.params.type = OptionType::Put;
            }
            else if (key == "exercise") {
                if (value == "European") config.params.exercise = ExerciseType::European;
                else if (value == "American") config.params.exercise = ExerciseType::American;
            }
            else if (key == "binomial_steps") config.binomial_steps = std::stoi(value);
            else if (key == "mc_simulations") config.mc_simulations = std::stoul(value);
            else if (key == "yield_curve") {
                std::stringstream ss(value);
                std::string point;
                while (std::getline(ss, point, ',')) {
                    auto colon = point.find(':');
                    if (colon != std::string::npos) {
                        double t = std::stod(point.substr(0, colon));
                        double r = std::stod(point.substr(colon + 1));
                        config.yield_points.push_back({t, r});
                    }
                }
            }
        }
        return config;
    }
};

int main(int argc, char* argv[]) {
    std::string config_file = (argc > 1) ? argv[1] : "config.txt";
    
    Config config;
    try {
        config = Config::load(config_file);
    } catch (const std::exception& e) {
        std::cerr << "Error: " << e.what() << "\n";
        std::cerr << "Usage: " << argv[0] << " [config_file]\n";
        return 1;
    }

    YieldCurve curve(config.yield_points);
    double r = curve.get_rate(config.params.T); 

    const auto& params = config.params;

    std::cout << "Option Pricing Engine\n";
    std::cout << "----------------------------\n";
    std::cout << "S: " << params.S << ", K: " << params.K << ", T: " << params.T 
              << ", Vol: " << params.v << ", Rate: " << r << "\n";
    std::cout << "Type: " << (params.type == OptionType::Call ? "Call" : "Put") 
              << ", Exercise: " << (params.exercise == ExerciseType::European ? "European" : "American") << "\n\n";

    BlackScholesEngine bsm;
    double price_bsm = bsm.price(params, r);
    std::cout << "[Black-Scholes] Price: " << std::fixed << std::setprecision(5) << price_bsm << "\n";

    GreeksEngine<BlackScholesEngine> greek_eng_bsm(bsm);
    auto greeks_bsm = greek_eng_bsm.compute(params, r);
    std::cout << "  Delta: " << greeks_bsm.delta << " Gamma: " << greeks_bsm.gamma << "\n";

    BinomialEngine binom(config.binomial_steps);
    double price_bin = binom.price(params, r);
    std::cout << "\n[Binomial CRR]  Price: " << price_bin << " (Steps: " << config.binomial_steps << ")\n";
    
    if (params.exercise == ExerciseType::American) {
        std::cout << "  [American Exercise] Price already reflects early exercise.\n";
    } else {
        OptionParams am_params = params;
        am_params.exercise = ExerciseType::American;
        std::cout << "  [American Comparison] Price: " << binom.price(am_params, r) << "\n";
    }

    MonteCarloEngine mc(config.mc_simulations);
    
    auto start = std::chrono::high_resolution_clock::now();
    double price_mc = mc.price(params, r);
    auto end = std::chrono::high_resolution_clock::now();
    std::chrono::duration<double> diff = end - start;

    std::cout << "\n[Monte Carlo]   Price: " << price_mc << " (Sims: " << config.mc_simulations / 1000 << "K)\n";
    std::cout << "  Time: " << diff.count() << "s\n";

    return 0;
}