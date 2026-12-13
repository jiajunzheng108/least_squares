#ifndef CSV_READER_H
#define CSV_READER_H

#include <string>
#include <vector>

// 读取由 Python 生成的简单数值 CSV：
// - 首行为表头，逗号分隔，须与 expectedHeaders 完全一致；
// - 每行按列解析为 double，空行跳过；
// - 字段数不符或数值解析失败时抛 std::runtime_error；
// - columns 按列存放，所有列等长。
void readCsvColumns(const std::string& path,
                    const std::vector<std::string>& expectedHeaders,
                    std::vector<std::vector<double>>& columns);

#endif
