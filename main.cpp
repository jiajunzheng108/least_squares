#include "pipeline/CubicBSplineKnotSelectionPipeline.h"
#include "pipeline/LineFitPipeline.h"
#include "pipeline/PlaneFitPipeline.h"
#include "pipeline/PooledSigmaCleanPipeline.h"
#include "utils/CsvReader.h"

#include <exception>
#include <iostream>
#include <stdexcept>
#include <string>
#include <vector>

namespace {

void printUsage() {
    std::cerr << "用法:\n"
              << "  least_squares.exe linefit  <csv>   # CSV 列: x,y\n"
              << "  least_squares.exe planefit <csv> [result.csv]   # CSV 列: x,y,z；可选 result.csv 写全精度结果\n"
              << "  least_squares.exe pooled-sigma <input.csv> <output.csv> "
                 "[--k 3.0] [--rule both|any]\n"
              << "      input.csv  列: point,sample,x,y\n"
              << "      output.csv 列: point,x0,y0,flagged,retained\n"
              << "  least_squares.exe bspline-select <input.csv> <fitted.csv> "
                 "<summary.csv> [--step 10] [--k N]\n"
              << "      input.csv  列: x,y\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc < 2) {
        printUsage();
        return 2;
    }

    const std::string mode = argv[1];

    try {
        if (mode == "linefit") {
            if (argc != 3) {
                printUsage();
                return 2;
            }
            std::vector<std::vector<double>> columns;
            readCsvColumns(argv[2], {"x", "y"}, columns);
            runLineFitPipeline(columns[0], columns[1]);
        } else if (mode == "planefit") {
            if (argc != 3 && argc != 4) {
                printUsage();
                return 2;
            }
            std::vector<std::vector<double>> columns;
            readCsvColumns(argv[2], {"x", "y", "z"}, columns);
            const std::string outputCsv = (argc == 4) ? argv[3] : "";
            runPlaneFitPipeline(columns[0], columns[1], columns[2], outputCsv);
        } else if (mode == "pooled-sigma") {
            if (argc < 4) {
                printUsage();
                return 2;
            }
            const std::string inputCsv = argv[2];
            const std::string outputCsv = argv[3];
            PooledSigmaConfig config;
            for (int i = 4; i < argc; ++i) {
                const std::string arg = argv[i];
                if (arg == "--k") {
                    if (i + 1 >= argc)
                        throw std::runtime_error("--k 缺少数值");
                    config.k = std::stod(argv[++i]);
                    if (!(config.k > 0.0))
                        throw std::runtime_error("--k 必须大于 0");
                } else if (arg == "--rule") {
                    if (i + 1 >= argc)
                        throw std::runtime_error("--rule 缺少取值");
                    const std::string rule = argv[++i];
                    if (rule == "both")
                        config.bothDirections = true;
                    else if (rule == "any")
                        config.bothDirections = false;
                    else
                        throw std::runtime_error(
                            "--rule 只能是 both 或 any");
                } else {
                    throw std::runtime_error("未知参数: " + arg);
                }
            }
            runPooledSigmaCleanPipeline(inputCsv, outputCsv, config);
        } else if (mode == "bspline-select") {
            if (argc < 5) {
                printUsage();
                return 2;
            }
            const std::string inputCsv = argv[2];
            const std::string fittedCsv = argv[3];
            const std::string summaryCsv = argv[4];
            CubicBSplineSelectionConfig config;
            for (int i = 5; i < argc; ++i) {
                const std::string arg = argv[i];
                if (arg == "--step") {
                    if (i + 1 >= argc)
                        throw std::runtime_error("--step 缺少数值");
                    config.initialStepPoints = std::stoi(argv[++i]);
                    if (config.initialStepPoints <= 0)
                        throw std::runtime_error("--step 必须大于 0");
                } else if (arg == "--k") {
                    if (i + 1 >= argc)
                        throw std::runtime_error("--k 缺少数值");
                    config.forcedKnots = std::stoi(argv[++i]);
                    if (config.forcedKnots < 0)
                        throw std::runtime_error("--k 不能为负");
                } else {
                    throw std::runtime_error("未知参数: " + arg);
                }
            }
            runCubicBSplineKnotSelectionPipeline(
                inputCsv, fittedCsv, summaryCsv, config);
        } else {
            printUsage();
            return 2;
        }
    } catch (const std::exception& e) {
        std::cerr << "失败: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
