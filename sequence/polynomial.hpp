#pragma once
// 同时扩展 cp::Sequence<T> 和 cp::Polynomial<T>。只用其中一项时直接包含对应头文件。
#include "../polynomial/fft.hpp"
#include "../polynomial/fwt.hpp"
#include "../polynomial/fps.hpp"
#include "../polynomial/recurrence.hpp"
