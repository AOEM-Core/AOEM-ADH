#include "asr_api.h"
#include <fstream>
#include <vector>
#include <cstdio>
#include <cmath>
int main(){
 std::ifstream f("YA14.bin",std::ios::binary|std::ios::ate);if(!f)return 1;
 std::vector<char> data(f.tellg());f.seekg(0);f.read(data.data(),data.size());auto h=asr_create(data.data(),data.size());
 uint32_t n,m,k;if(!asr_counts(h,&n,&m,&k)||asr_version()!=2)return 2;
 std::vector<float> a(k),v(n*3),base(n*3);std::vector<uint32_t> q(m*4);
 if(!asr_quads(h,q.data(),q.size())||!asr_evaluate(h,a.data(),k,base.data(),base.size()))return 3;
 for(auto i:q)if(i>=n)return 4;
 for(auto &x:a){x=.65f;if(!asr_evaluate(h,a.data(),k,v.data(),v.size())||v==base)return 5;for(float e:v)if(!std::isfinite(e))return 6;x=0;}
 if(asr_evaluate(h,a.data(),k-1,v.data(),v.size())||asr_evaluate(h,a.data(),k,v.data(),v.size()-1))return 7;
 data[32]^=1;if(asr_create(data.data(),data.size()))return 8;
 std::ifstream pose("qt-pose.raw",std::ios::binary);if(!pose.read((char*)a.data(),k*4))return 9;
 if(!asr_evaluate(h,a.data(),k,v.data(),v.size()))return 10;
 std::ifstream qt("qt-xyz.raw",std::ios::binary);if(!qt.read((char*)base.data(),base.size()*4)||v!=base)return 11;
 asr_destroy(h);printf("ABI 2    vertices %u   quads %u   channels %u   Qt pose equal, invalid size and modified data rejected\n",n,m,k);return 0;}
