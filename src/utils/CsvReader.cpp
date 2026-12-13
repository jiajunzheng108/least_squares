// 简单数值 CSV 读取（表头 + 逗号分隔的数值列）
#include "utils/CsvReader.h"

#include <cctype>
#include <cstddef>
#include <fstream>
#include <sstream>
#include <stdexcept>

namespace {

std::string stripCr(std::string line) {
    if (!line.empty() && line.back() == '\r')
        line.pop_back();
    return line;
}

std::string trim(const std::string& text) {
    std::size_t begin = 0;
    while (begin < text.size() &&
           std::isspace(static_cast<unsigned char>(text[begin])))
        ++begin;
    std::size_t end = text.size();
    while (end > begin &&
           std::isspace(static_cast<unsigned char>(text[end - 1])))
        --end;
    return text.substr(begin, end - begin);
}

std::vector<std::string> splitFields(const std::string& line) {
    std::vector<std::string> fields;
    std::string field;
    std::istringstream in(line);
    while (std::getline(in, field, ','))
        fields.push_back(trim(field));
    // std::getline 不会为行尾逗号产生最后一个空字段，这里补上。
    if (!line.empty() && line.back() == ',')
        fields.emplace_back();
    return fields;
}

double parseNumber(const std::string& text, std::size_t lineNo) {
    if (text.empty())
        throw std::runtime_error("CSV 第 " + std::to_string(lineNo) +
                                 " 行存在空字段");
    std::size_t used = 0;
    double value = 0.0;
    try {
        value = std::stod(text, &used);
    } catch (const std::exception&) {
        throw std::runtime_error("CSV 第 " + std::to_string(lineNo) +
                                 " 行无法解析数值: " + text);
    }
    if (used != text.size())
        throw std::runtime_error("CSV 第 " + std::to_string(lineNo) +
                                 " 行无法解析数值: " + text);
    return value;
}

}  // namespace

void readCsvColumns(const std::string& path,
                    const std::vector<std::string>& expectedHeaders,
                    std::vector<std::vector<double>>& columns) {
    std::ifstream in(path);
    if (!in)
        throw std::runtime_error("无法打开 CSV: " + path);

    std::string line;
    std::size_t lineNo = 0;

    // 找到第一行非空内容作为表头。
    do {
        if (!std::getline(in, line))
            throw std::runtime_error("CSV 为空: " + path);
        ++lineNo;
        line = stripCr(line);
    } while (line.empty());

    const std::vector<std::string> header = splitFields(line);
    if (header.size() != expectedHeaders.size())
        throw std::runtime_error("CSV 表头列数不匹配，期望 " +
                                 std::to_string(expectedHeaders.size()) +
                                 " 列，实际 " + std::to_string(header.size()));
    for (std::size_t i = 0; i < header.size(); ++i) {
        if (header[i] != expectedHeaders[i])
            throw std::runtime_error("CSV 第 " + std::to_string(i + 1) +
                                     " 列表头应为 " + expectedHeaders[i] +
                                     "，实际为 " + header[i]);
    }

    columns.assign(expectedHeaders.size(), {});
    while (std::getline(in, line)) {
        ++lineNo;
        line = stripCr(line);
        if (line.empty())
            continue;
        const std::vector<std::string> fields = splitFields(line);
        if (fields.size() != header.size())
            throw std::runtime_error("CSV 第 " + std::to_string(lineNo) +
                                     " 行列数不正确");
        for (std::size_t i = 0; i < fields.size(); ++i)
            columns[i].push_back(parseNumber(fields[i], lineNo));
    }

    if (columns.empty() || columns[0].empty())
        throw std::runtime_error("CSV 中没有数据行: " + path);
}
