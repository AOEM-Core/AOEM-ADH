#pragma once
#include <stdint.h>
#ifdef ASR_BUILD
#define ASR __declspec(dllexport)
#else
#define ASR __declspec(dllimport)
#endif
#ifdef __cplusplus
extern "C" {
#endif
// Host owns buffers. Input is YA14.bin, little-endian. Keep each handle alive until all calls finish.
ASR uint32_t asr_version(void);
ASR void* asr_create(const void* asset,uint64_t bytes);
ASR void asr_destroy(void* handle);
ASR int asr_counts(void* handle,uint32_t* vertices,uint32_t* quads,uint32_t* controls);
ASR int asr_quads(void* handle,uint32_t* indices,uint32_t capacity);
ASR int asr_evaluate(void* handle,const float* pose,uint32_t count,float* xyz,uint32_t float_capacity);
#ifdef __cplusplus
}
#endif
