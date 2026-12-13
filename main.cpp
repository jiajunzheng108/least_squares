#include "pipeline/LineFitPipeline.h"
#include "pipeline/PlaneFitPipeline.h"
#include "utils/CsvReader.h"

#include <exception>
#include <iostream>
#include <string>
#include <vector>

namespace {

void printUsage() {
    std::cerr << "用法:\n"
              << "  least_squares.exe linefit  <csv>   # CSV 列: x,y\n"
              << "  least_squares.exe planefit <csv>   # CSV 列: x,y,z\n";
}

}  // namespace

int main(int argc, char** argv) {
    if (argc != 3) {
        printUsage();
        return 2;
    }

    const std::string mode = argv[1];
    const std::string csvPath = argv[2];

    try {
        if (mode == "linefit") {
            std::vector<std::vector<double>> columns;
            readCsvColumns(csvPath, {"x", "y"}, columns);
            runLineFitPipeline(columns[0], columns[1]);
        } else if (mode == "planefit") {
            std::vector<std::vector<double>> columns;
            readCsvColumns(csvPath, {"x", "y", "z"}, columns);
            runPlaneFitPipeline(columns[0], columns[1], columns[2]);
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
