#include "dare_fuzz_target.h"

#include <cstddef>
#include <cstdint>

extern "C" int LLVMFuzzerTestOneInput(const std::uint8_t* data, std::size_t size)
{
    return ctrlpp::fuzz::dare_target::one_input(data, size, false);
}
