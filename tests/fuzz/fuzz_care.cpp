#include "care_fuzz_target.h"

#include <cstddef>
#include <cstdint>

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t* data, std::size_t size)
{
    return ctrlpp::fuzz::care_target::one_input(data, size, false);
}
