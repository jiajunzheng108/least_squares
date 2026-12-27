#ifndef POOLED_SIGMA_CLEAN_PIPELINE_H
#define POOLED_SIGMA_CLEAN_PIPELINE_H

#include "core/PooledSigmaClean.h"

#include <string>

// 读取长表 CSV(point,sample,x,y)，执行合并 σ 清洗，打印审计信息，
// 并把逐点结果写到 outputCsv(point,x0,y0,flagged,retained)。
PooledSigmaResult runPooledSigmaCleanPipeline(
    const std::string& inputCsv,
    const std::string& outputCsv,
    const PooledSigmaConfig& config);

#endif
