#define ASR_BUILD
#include "asr_api.h"
#include "Core.h"
#include <memory>
#include <windows.h>
#include <bcrypt.h>
uint32_t asr_version(){return 2;}
void* asr_create(const void* asset,uint64_t bytes){
 if(!asset||bytes>UINT32_MAX)return nullptr;
 try{
 unsigned char digest[32];BCRYPT_ALG_HANDLE alg=nullptr;
 if(BCryptOpenAlgorithmProvider(&alg,BCRYPT_SHA256_ALGORITHM,nullptr,0))return nullptr;
 auto status=BCryptHash(alg,nullptr,0,(PUCHAR)asset,ULONG(bytes),digest,32);
 BCryptCloseAlgorithmProvider(alg,0);if(status)return nullptr;
 const char* hex="0123456789abcdef";
 auto match=[&](const char* expected){for(int i=0;i<32;i++)if(hex[digest[i]>>4]!=expected[i*2]||hex[digest[i]&15]!=expected[i*2+1])return false;return true;};
 if(!match(Rig::hash)&&!match(Rig::publicHash))return nullptr;
 auto r=std::make_unique<Rig>();if(!r->read(static_cast<const char*>(asset),bytes))return nullptr;return r.release();
 }catch(...){return nullptr;}}
void asr_destroy(void* h){delete static_cast<Rig*>(h);}
int asr_counts(void* h,uint32_t* n,uint32_t* m,uint32_t* k){if(!h||!n||!m||!k)return 0;*n=Rig::N;*m=Rig::M;*k=184;return 1;}
int asr_quads(void* h,uint32_t* p,uint32_t cap){if(!p||!h||cap<4*Rig::M)return 0;memcpy(p,static_cast<Rig*>(h)->quads.data(),Rig::M*16);return 1;}
int asr_evaluate(void* h,const float* a,uint32_t n,float* dst,uint32_t cap){
 if(!h||!a||n!=184||!dst||cap<Rig::N*3)return 0;
 Pose p;for(int i=0;i<184;i++){if(!std::isfinite(a[i])||std::abs(a[i])>1.00001f)return 0;p[i]=a[i];}
 try{auto v=static_cast<Rig*>(h)->eval(p);memcpy(dst,v.data(),v.size()*sizeof(V));return 1;}catch(...){return 0;}}
