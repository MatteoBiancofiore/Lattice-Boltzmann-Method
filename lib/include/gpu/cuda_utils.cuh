#ifndef CUDA_UTILS_CUH
#define CUDA_UTILS_CUH

#include <cuda_runtime.h>
#include <stdio.h>

// Error checking macro
#define CHECK(call) \
{ \
    const cudaError_t error = call;                                                   \
    if (error != cudaSuccess)                                                         \
    {                                                                                 \
        fprintf(stderr, "Error: %s:%d, ", __FILE__, __LINE__);                        \
        fprintf(stderr, "code: %d, reason: %s\n", error, cudaGetErrorString(error));  \
        exit(1);                                                                      \
    }                                                                                 \
}

#define CUDA_CHECK_KERNEL()                                                    \
  do {                                                                         \
    cudaError_t err = cudaGetLastError();                                      \
    if (err != cudaSuccess) {                                                  \
      fprintf(stderr, "CUDA kernel launch error at %s:%d: %s\n", __FILE__,     \
              __LINE__, cudaGetErrorString(err));                              \
      exit(EXIT_FAILURE);                                                      \
    }                                                                          \
  } while (0)

#endif // CUDA_UTILS_CUH