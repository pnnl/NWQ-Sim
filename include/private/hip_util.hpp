#pragma once

#include <hip/hip_runtime.h>

/***********************************************
 * AMD GPU specific attributes
 ***********************************************/
#define THREADS_CTA_HIP 256

#define LOCAL_G_HIP(arr, i) arr[(i)]
#define LOCAL_P_HIP(arr, i, val) arr[(i)] = val;
#define BARR_HIP grid.sync();

/***********************************************
 * Error Checking:
 ***********************************************/
// Error checking for HIP API call
#define hipSafeCall(err) __hipSafeCall(err, __FILE__, __LINE__)
inline void __hipSafeCall(hipError_t err, const char *file, const int line)
{
#ifdef GPU_ERROR_CHECK
    if (hipSuccess != err)
    {
        fprintf(stderr, "hipSafeCall() failed at %s:%i : %s\n",
                file, line, hipGetErrorString(err));
        exit(-1);
    }
#endif
    return;
}
// Error checking for HIP kernel call
#define hipCheckError() __hipCheckError(__FILE__, __LINE__)
inline void __hipCheckError(const char *file, const int line)
{
#ifdef GPU_ERROR_CHECK
    hipError_t err = hipGetLastError();
    if (hipSuccess != err)
    {
        fprintf(stderr, "hipCheckError() failed at %s:%i : %s\n",
                file, line, hipGetErrorString(err));
        exit(-1);
    }
    // Expensive checking
    err = hipDeviceSynchronize();
    if (hipSuccess != err)
    {
        fprintf(stderr, "hipCheckError() with sync failed at %s:%i : %s\n",
                file, line, hipGetErrorString(err));
        exit(-1);
    }
#endif
    return;
}
/***********************************************
 * Memory allocation and free
 ***********************************************/
// CPU host allocation
#define SAFE_ALOC_HOST_HIP(X, Y) hipSafeCall(hipHostMalloc((void **)&(X), (Y)));
// GPU device allocation
#define SAFE_ALOC_GPU_HIP(X, Y) hipSafeCall(hipMalloc((void **)&(X), (Y)));
// CPU host free
#define SAFE_FREE_HOST_HIP(X)          \
    if ((X) != NULL)                   \
    {                                  \
        hipSafeCall(hipHostFree((X))); \
        (X) = NULL;                    \
    }
// GPU device free
#define SAFE_FREE_GPU_HIP(X)       \
    if ((X) != NULL)               \
    {                              \
        hipSafeCall(hipFree((X))); \
        (X) = NULL;                \
    }
/***********************************************
 * GPU Timer based on HIP event
 ***********************************************/
// GPU Timer object definition
typedef struct GPU_Timer
{
    GPU_Timer()
    {
        hipSafeCall(hipEventCreate(&this->start));
        hipSafeCall(hipEventCreate(&this->stop));
    }
    ~GPU_Timer()
    {
        hipSafeCall(hipEventDestroy(this->start));
        hipSafeCall(hipEventDestroy(this->stop));
    }
    void start_timer() { hipSafeCall(hipEventRecord(this->start)); }
    void stop_timer() { hipSafeCall(hipEventRecord(this->stop)); }
    double measure()
    {
        hipSafeCall(hipEventSynchronize(this->stop));
        float millisconds = 0;
        hipSafeCall(hipEventElapsedTime(&millisconds, this->start, this->stop));
        return (double)millisconds;
    }
    hipEvent_t start;
    hipEvent_t stop;
} gpu_timer;

/***********************************************
 * VQE Related Functions
 ***********************************************/

__device__ bool hasEvenParity(unsigned long long x, const size_t *in_bits, const size_t in_bits_size)
{
    size_t count = 0;
    for (size_t i = 0; i < in_bits_size; ++i)
    {
        if (x & (1ULL << in_bits[i]))
        {
            count++;
        }
    }
    return (count % 2) == 0;
}

__device__ double parity(unsigned long long num)
{
    num ^= num >> 32;
    num ^= num >> 16;
    num ^= num >> 8;
    num ^= num >> 4;
    num &= 0xf;
    return (0x6996 >> num) & 1;
}

// The grid is sized for occupancy. Each thread sums its entire stride
// before contributing once to the expectation value.
template <bool all_bits>
__device__ inline void accumulate_exp_z(const size_t *in_bits, size_t in_bits_size,
                                        const double *sv_real, const double *sv_imag,
                                        double *result, unsigned long long dim)
{
    const auto block = blockIdx.x + 1ULL * gridDim.x * blockIdx.y;
    const auto tid = threadIdx.x + block * blockDim.x;
    const auto stride = 1ULL * gridDim.x * gridDim.y * blockDim.x;
    if (tid >= dim)
        return;

    double sum = 0.0;
    for (auto idx = tid; idx < dim; idx += stride)
    {
        const bool odd = all_bits ? parity(idx) != 0 : !hasEvenParity(idx, in_bits, in_bits_size);
        sum += (odd ? -1.0 : 1.0) * (sv_real[idx] * sv_real[idx] + sv_imag[idx] * sv_imag[idx]);
    }
    atomicAdd(result, sum);
}

__global__ void gpu_exp_z_bits(const size_t *in_bits, size_t in_bits_size, const double *sv_real, const double *sv_imag, double *result, const unsigned long long dim)
{
    accumulate_exp_z<false>(in_bits, in_bits_size, sv_real, sv_imag, result, dim);
}

__global__ void gpu_exp_z(const double *sv_real, const double *sv_imag, double *result, const unsigned long long dim)
{
    accumulate_exp_z<true>(nullptr, 0, sv_real, sv_imag, result, dim);
}

    
