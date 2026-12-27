#ifndef CSV_WRITER_H
#define CSV_WRITER_H

#include <string>
#include <vector>

// 把数值列写成简单 CSV：首行为表头，逗号分隔，浮点使用 17 位有效数字。
// headers 与 columns 数量必须一致，所有列长度必须一致，否则抛 std::runtime_error。
void writeCsvColumns(const std::string& path,
                     const std::vector<std::string>& headers,
                     const std::vector<std::vector<double>>& columns);

#endif
