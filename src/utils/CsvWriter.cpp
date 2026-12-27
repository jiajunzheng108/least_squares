// 简单数值 CSV 写出（表头 + 逗号分隔的数值列）
#include "utils/CsvWriter.h"

#include <cstddef>
#include <fstream>
#include <iomanip>
#include <locale>
#include <stdexcept>

void writeCsvColumns(const std::string& path,
                     const std::vector<std::string>& headers,
                     const std::vector<std::vector<double>>& columns) {
    if (headers.size() != columns.size())
        throw std::runtime_error("CSV 表头与数据列数量不一致");

    const std::size_t rowCount = columns.empty() ? 0 : columns[0].size();
    for (const std::vector<double>& column : columns) {
        if (column.size() != rowCount)
            throw std::runtime_error("CSV 各列长度不一致");
    }

    std::ofstream out(path);
    if (!out)
        throw std::runtime_error("无法写入 CSV: " + path);
    out.imbue(std::locale::classic());
    out << std::setprecision(17);

    for (std::size_t c = 0; c < headers.size(); ++c) {
        if (c > 0)
            out << ',';
        out << headers[c];
    }
    out << '\n';

    for (std::size_t row = 0; row < rowCount; ++row) {
        for (std::size_t c = 0; c < columns.size(); ++c) {
            if (c > 0)
                out << ',';
            out << columns[c][row];
        }
        out << '\n';
    }

    if (!out)
        throw std::runtime_error("写入 CSV 时发生错误: " + path);
}
