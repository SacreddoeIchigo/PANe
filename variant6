#include <algorithm>
#include <cmath>
#include <cstdlib>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <map>
#include <string>
#include <vector>

// Вариант 6: Ту-154, 400 м / 320 км/ч -> 6500 м / 900 км/ч
constexpr double G = 9.81;
constexpr double PI = 3.14159265358979323846;

constexpr double INITIAL_MASS = 98000.0; // кг
constexpr double WING_AREA = 201.0;      // м^2

constexpr double ALPHA_MIN = -2.0 * PI / 180.0;
constexpr double ALPHA_MAX = 16.0 * PI / 180.0;
constexpr double CY_MAX = 1.50;

constexpr double THRUST_LIMIT = 0.90; // 90% от рассчитанной номинальной тяги
constexpr double CP = 0.72;           // кг/(кгс*ч), принято постоянным

constexpr double H_START = 400.0;
constexpr double H_FINISH = 6500.0;
constexpr double V_START_KMH = 320.0;
constexpr double V_FINISH_KMH = 900.0;

// Число интервалов сетки. Увеличение уточняет сетку,
// но может сильно увеличить время расчёта.
constexpr int N_V = 8;
constexpr int N_H = 13;

// Шаг группировки накопленного расхода топлива для DP.
constexpr double FUEL_BIN_KG = 25.0;

struct AtmospherePoint {
    double h;
    double rho;
    double soundSpeed;
};

class Atmosphere {
public:
    Atmosphere() {
        table = {
            {0,     1.22500, 340.294},
            {500,   1.16727, 338.370},
            {1000,  1.11166, 336.435},
            {2000,  1.00655, 332.532},
            {3000,  0.909254, 328.584},
            {4000,  0.819347, 324.589},
            {5000,  0.736429, 320.545},
            {6000,  0.660111, 316.452},
            {7000,  0.590018, 312.306},
            {8000,  0.526783, 308.105},
            {9000,  0.467063, 303.848},
            {10000, 0.413510, 299.532}
        };
    }

    double density(double h) const {
        return interpolate(h, false);
    }

    double soundSpeed(double h) const {
        return interpolate(h, true);
    }

private:
    std::vector<AtmospherePoint> table;

    double interpolate(double h, bool sound) const {
        if (h <= table.front().h) {
            return sound ? table.front().soundSpeed : table.front().rho;
        }
        if (h >= table.back().h) {
            return sound ? table.back().soundSpeed : table.back().rho;
        }

        for (std::size_t i = 0; i + 1 < table.size(); ++i) {
            if (h >= table[i].h && h <= table[i + 1].h) {
                const double fraction =
                    (h - table[i].h) / (table[i + 1].h - table[i].h);

                const double y1 = sound ? table[i].soundSpeed : table[i].rho;
                const double y2 = sound ? table[i + 1].soundSpeed
                                        : table[i + 1].rho;
                return y1 + fraction * (y2 - y1);
            }
        }

        return sound ? table.back().soundSpeed : table.back().rho;
    }
};

// Приближённая модель тяги трёх НК-8-2.
// Тяга возвращается в кгс.
double nominalThrustKgf(double h, double mach) {
    double altitudeKm = h / 1000.0;
    altitudeKm = std::clamp(altitudeKm, 0.0, 11.0);
    mach = std::max(0.0, mach);

    const double altitudeFactor = 1.0 - 0.55 * altitudeKm / 11.0;
    const double machFactor = std::max(0.70, 1.0 - 0.10 * mach);

    return 3.0 * 9500.0 * altitudeFactor * machFactor;
}

double thrustKgf(double h, double mach) {
    return THRUST_LIMIT * nominalThrustKgf(h, mach);
}

struct Forces {
    bool ok = false;
    double alpha = 0.0;
    double sx = 0.0;
    double sy = 0.0;
    double cy = 0.0;
    double cx = 0.0;
    double thrustKgf = 0.0;
    double error = 1.0e300;
};

struct Segment {
    bool ok = false;
    double time = 0.0;
    double fuel = 0.0;
    double distance = 0.0;
    double alpha = 0.0;
    double theta = 0.0;
    double thrustKgf = 0.0;
};

struct TrajectoryNode {
    std::string mode;
    int kv = 0;
    int kh = 0;
    double time = 0.0;
    double altitude = 0.0;
    double velocityMs = 0.0;
    double distance = 0.0;
    double fuel = 0.0;
    double mass = INITIAL_MASS;
    double alpha = 0.0;
    double theta = 0.0;
    double thrustKgf = 0.0;
    int parent = -1;
};

double liftCoefficient(double alphaRad) {
    const double alphaDeg = alphaRad * 180.0 / PI;
    return 0.20 + 0.085 * alphaDeg;
}

double dragCoefficient(double cy) {
    constexpr double CX0 = 0.020;
    constexpr double K_MAX = 15.5;
    const double aPolar = 1.0 / (4.0 * K_MAX * K_MAX * CX0);
    return CX0 + aPolar * cy * cy;
}

bool solveForces(
    int mode,
    const Atmosphere& atmosphere,
    double h,
    double v,
    double mass,
    double K,
    Forces& best
) {
    const double rho = atmosphere.density(h);
    const double sound = atmosphere.soundSpeed(h);

    if (rho <= 0.0 || sound <= 0.0 || v <= 0.0 || mass <= 0.0) {
        return false;
    }

    const double mach = v / sound;
    const double pKgf = thrustKgf(h, mach);
    const double thrustN = pKgf * G;
    const double weightN = mass * G;
    const double q = 0.5 * rho * v * v;

    auto tryAlpha = [&](double alpha, Forces& result) {
        const double cy = liftCoefficient(alpha);
        if (cy > CY_MAX || cy < -CY_MAX) {
            return;
        }

        const double cx = dragCoefficient(cy);
        const double lift = q * WING_AREA * cy;
        const double drag = q * WING_AREA * cx;

        const double sx = thrustN * std::cos(alpha) - drag;
        const double sy = thrustN * std::sin(alpha) + lift;

        double error = 1.0e300;
        bool acceptable = false;

        if (mode == 0) {
            // Горизонтальный разгон: вертикальные силы приблизительно
            // уравновешивают вес.
            if (sx > 0.0) {
                error = std::abs(sy - weightN);
                acceptable = true;
            }
        } else if (mode == 1) {
            // Набор высоты без разгона.
            if (sx > 0.0 && sy > 0.0 && sx <= weightN) {
                error = std::abs(sx * sx + sy * sy - weightN * weightN)
                        / (weightN * weightN);
                acceptable = true;
            }
        } else {
            // Набор высоты с разгоном.
            const double denominator = mass * (v / K + G);
            if (denominator <= 0.0) {
                return;
            }

            const double sinTheta = sx / denominator;
            const double cosTheta = sy / weightN;

            if (sinTheta > 0.0 && sinTheta < 1.0 && cosTheta > 0.0) {
                error = std::abs(sinTheta * sinTheta
                               + cosTheta * cosTheta - 1.0);
                acceptable = true;
            }
        }

        if (acceptable && error < result.error) {
            result.ok = true;
            result.error = error;
            result.alpha = alpha;
            result.sx = sx;
            result.sy = sy;
            result.cy = cy;
            result.cx = cx;
            result.thrustKgf = pKgf;
        }
    };

    constexpr int SEARCH_POINTS = 401;
    Forces coarse;

    for (int i = 0; i < SEARCH_POINTS; ++i) {
        const double alpha =
            ALPHA_MIN + (ALPHA_MAX - ALPHA_MIN) * i / (SEARCH_POINTS - 1);
        tryAlpha(alpha, coarse);
    }

    if (!coarse.ok) {
        return false;
    }

    best = coarse;

    double step = (ALPHA_MAX - ALPHA_MIN) / (SEARCH_POINTS - 1);
    for (int pass = 0; pass < 12; ++pass) {
        step *= 0.5;

        Forces localBest;
        for (int offset = -1; offset <= 1; ++offset) {
            const double alpha = best.alpha + offset * step;
            if (alpha < ALPHA_MIN || alpha > ALPHA_MAX) {
                continue;
            }
            tryAlpha(alpha, localBest);
        }

        if (localBest.ok) {
            best = localBest;
        }
    }

    if (mode == 0 && best.error > 5000.0) return false;
    if (mode != 0 && best.error > 0.01) return false;

    return true;
}

bool calculateSegmentAtMass(
    int mode,
    const Atmosphere& atmosphere,
    double v1,
    double h1,
    double v2,
    double h2,
    double mass,
    Segment& result
) {
    double v = 0.0;
    double h = 0.0;
    double K = 1.0;

    if (mode == 0) {
        v = 0.5 * (v1 + v2);
        h = h1;
    } else if (mode == 1) {
        v = v1;
        h = 0.5 * (h1 + h2);
    } else {
        v = 0.5 * (v1 + v2);
        h = 0.5 * (h1 + h2);
        K = (h2 - h1) / (v2 - v1);
    }

    Forces forces;
    if (!solveForces(mode, atmosphere, h, v, mass, K, forces)) {
        return false;
    }

    double time = 0.0;
    double distance = 0.0;
    double theta = 0.0;
    const double weightN = mass * G;

    if (mode == 0) {
        const double acceleration = forces.sx / mass;
        if (acceleration <= 1.0e-6) return false;

        time = (v2 - v1) / acceleration;
        distance = (v2 * v2 - v1 * v1) / (2.0 * acceleration);
        theta = 0.0;
    } else if (mode == 1) {
        const double sinTheta = forces.sx / weightN;
        if (sinTheta <= 1.0e-4 || sinTheta >= 1.0) return false;

        theta = std::asin(sinTheta);
        time = (h2 - h1) / (v * sinTheta);
        distance = (h2 - h1) * std::cos(theta) / sinTheta;
    } else {
        const double denominator = mass * (v / K + G);
        if (denominator <= 0.0) return false;

        const double sinTheta = forces.sx / denominator;
        if (sinTheta <= 1.0e-4 || sinTheta >= 1.0) return false;

        theta = std::asin(sinTheta);
        time = (K / sinTheta) * std::log(v2 / v1);
        distance = (h2 - h1) * std::cos(theta) / sinTheta;
    }

    if (!std::isfinite(time) || !std::isfinite(distance)
        || time <= 0.0 || distance < 0.0) {
        return false;
    }

    result.ok = true;
    result.time = time;
    result.distance = distance;
    result.alpha = forces.alpha;
    result.theta = theta;
    result.thrustKgf = forces.thrustKgf;
    result.fuel = CP * forces.thrustKgf * time / 3600.0;

    return std::isfinite(result.fuel) && result.fuel >= 0.0;
}

// Несколько раз пересчитываем силы при средней массе участка.
// Масса уменьшается на израсходованное топливо.
bool calculateSegment(
    int mode,
    const Atmosphere& atmosphere,
    double v1,
    double h1,
    double v2,
    double h2,
    double massStart,
    Segment& result
) {
    double massEstimate = massStart;

    for (int iteration = 0; iteration < 8; ++iteration) {
        Segment current;
        if (!calculateSegmentAtMass(
                mode, atmosphere, v1, h1, v2, h2, massEstimate, current)) {
            return false;
        }

        const double massEnd = massStart - current.fuel;
        if (massEnd <= 0.0) {
            return false;
        }

        const double newEstimate = 0.5 * (massStart + massEnd);
        result = current;

        if (std::abs(newEstimate - massEstimate) < 0.01) {
            break;
        }
        massEstimate = newEstimate;
    }

    return result.ok && massStart - result.fuel > 0.0;
}

int main() {
    const double vStart = V_START_KMH / 3.6;
    const double vFinish = V_FINISH_KMH / 3.6;
    const double dV = (vFinish - vStart) / N_V;
    const double dH = (H_FINISH - H_START) / N_H;

    const Atmosphere atmosphere;

    // Каждый узел хранит несколько состояний с различным накопленным топливом.
    using StateMap = std::map<long long, int>;
    std::vector<std::vector<StateMap>> states(
        N_V + 1, std::vector<StateMap>(N_H + 1)
    );
    std::vector<TrajectoryNode> labels;

    TrajectoryNode start;
    start.mode = "start";
    start.kv = 0;
    start.kh = 0;
    start.altitude = H_START;
    start.velocityMs = vStart;
    start.mass = INITIAL_MASS;
    start.parent = -1;

    labels.push_back(start);
    states[0][0][0] = 0;

    auto addState = [&](int kv, int kh, int parentId,
                        const std::string& mode, const Segment& segment) {
        const TrajectoryNode& from = labels[parentId];

        const double totalFuel = from.fuel + segment.fuel;
        const double newMass = INITIAL_MASS - totalFuel;
        if (newMass <= 0.0) return;

        const long long bin =
            static_cast<long long>(std::ceil(totalFuel / FUEL_BIN_KG));

        auto& nodeStates = states[kv][kh];
        const auto found = nodeStates.find(bin);

        // В одну корзину оставляем вариант с меньшим фактическим расходом.
        if (found != nodeStates.end()
            && labels[found->second].fuel <= totalFuel) {
            return;
        }

        TrajectoryNode node;
        node.mode = mode;
        node.kv = kv;
        node.kh = kh;
        node.time = from.time + segment.time;
        node.altitude = H_START + kh * dH;
        node.velocityMs = vStart + kv * dV;
        node.distance = from.distance + segment.distance;
        node.fuel = totalFuel;
        node.mass = newMass;
        node.alpha = segment.alpha;
        node.theta = segment.theta;
        node.thrustKgf = segment.thrustKgf;
        node.parent = parentId;

        labels.push_back(node);
        nodeStates[bin] = static_cast<int>(labels.size() - 1);
    };

    // Все переходы направлены к большим индексам, поэтому узлы
    // можно обрабатывать в топологическом порядке.
    for (int kv = 0; kv <= N_V; ++kv) {
        for (int kh = 0; kh <= N_H; ++kh) {
            std::vector<int> currentStates;
            for (const auto& item : states[kv][kh]) {
                currentStates.push_back(item.second);
            }

            for (const int labelId : currentStates) {
                const TrajectoryNode current = labels[labelId];

                const double v1 = vStart + kv * dV;
                const double h1 = H_START + kh * dH;

                // 0: разгон без набора высоты.
                if (kv < N_V) {
                    const double v2 = vStart + (kv + 1) * dV;
                    Segment segment;
                    if (calculateSegment(
                            0, atmosphere, v1, h1, v2, h1,
                            current.mass, segment)) {
                        addState(kv + 1, kh, labelId, "accel", segment);
                    }
                }

                // 1: набор высоты без разгона.
                if (kh < N_H) {
                    const double h2 = H_START + (kh + 1) * dH;
                    Segment segment;
                    if (calculateSegment(
                            1, atmosphere, v1, h1, v1, h2,
                            current.mass, segment)) {
                        addState(kv, kh + 1, labelId, "climb", segment);
                    }
                }

                // 2: набор высоты с разгоном.
                if (kv < N_V && kh < N_H) {
                    const double v2 = vStart + (kv + 1) * dV;
                    const double h2 = H_START + (kh + 1) * dH;
                    Segment segment;
                    if (calculateSegment(
                            2, atmosphere, v1, h1, v2, h2,
                            current.mass, segment)) {
                        addState(kv + 1, kh + 1, labelId,
                                 "climb-accel", segment);
                    }
                }
            }
        }
    }

    if (states[N_V][N_H].empty()) {
        std::cerr << "Допустимая траектория не найдена.\n"
                  << "Проверьте модель тяги, сетку и условия баланса сил.\n";
        return 1;
    }

    // Выбираем конечное состояние с минимальным расходом топлива.
    int bestId = -1;
    double bestFuel = 1.0e300;

    for (const auto& item : states[N_V][N_H]) {
        const int id = item.second;
        if (labels[id].fuel < bestFuel) {
            bestFuel = labels[id].fuel;
            bestId = id;
        }
    }

    if (bestId < 0) {
        std::cerr << "Не удалось выбрать конечное состояние.\n";
        return 1;
    }

    std::vector<int> path;
    for (int id = bestId; id >= 0; id = labels[id].parent) {
        path.push_back(id);
    }
    std::reverse(path.begin(), path.end());

    const TrajectoryNode& finish = labels[bestId];

    std::cout << std::fixed << std::setprecision(2);
    std::cout << "Ту-154, вариант 6 — минимум топлива\n"
              << "Начало: " << H_START << " м, " << V_START_KMH << " км/ч\n"
              << "Конец:  " << H_FINISH << " м, " << V_FINISH_KMH << " км/ч\n"
              << "Ограничение тяги: " << THRUST_LIMIT * 100.0 << "%\n"
              << "Расход топлива: " << finish.fuel << " кг\n"
              << "Время манёвра: " << finish.time << " с\n"
              << "Дальность: " << finish.distance << " м\n"
              << "Масса в конце: " << finish.mass << " кг\n"
              << "Шаг сетки по скорости: " << V_FINISH_KMH - V_START_KMH
                    << " / " << N_V << " км/ч\n"
              << "Шаг сетки по высоте: " << dH << " м\n";

    std::ofstream csv("variant6_min_fuel.csv");
    if (!csv) {
        std::cerr << "Не удалось создать variant6_min_fuel.csv\n";
        return 1;
    }

    csv << std::setprecision(12);
    csv << "time_s,altitude_m,velocity_ms,velocity_kmh,distance_m,"
           "fuel_kg,mass_kg,alpha_deg,theta_deg,thrust_kgf,mode\n";

    for (const int id : path) {
        const TrajectoryNode& node = labels[id];
        csv << node.time << ','
            << node.altitude << ','
            << node.velocityMs << ','
            << node.velocityMs * 3.6 << ','
            << node.distance << ','
            << node.fuel << ','
            << node.mass << ','
            << node.alpha * 180.0 / PI << ','
            << node.theta * 180.0 / PI << ','
            << node.thrustKgf << ','
            << node.mode << '\n';
    }

    csv.close();
    std::cout << "Результат сохранён в variant6_min_fuel.csv\n";

    // Если Python или matplotlib отсутствуют, расчёт и CSV всё равно готовы.
    const int plotStatus = std::system("python plot_variant6.py");
    if (plotStatus != 0) {
        std::cout << "Не удалось автоматически запустить графики.\n"
                  << "Запустите отдельно: python plot_variant6.py\n";
    }

    return 0;
}
