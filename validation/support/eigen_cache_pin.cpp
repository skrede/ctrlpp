#include <Eigen/Core>

namespace
{
// Eigen sizes its product blocking from the cache sizes it queries at run time, so the same case rounds
// differently on different runners; fixed sizes make every runner block alike.
struct eigen_cache_pin
{
    eigen_cache_pin() { Eigen::setCpuCacheSizes(32 * 1024, 256 * 1024, 2 * 1024 * 1024); }
};

eigen_cache_pin const pin;
}
