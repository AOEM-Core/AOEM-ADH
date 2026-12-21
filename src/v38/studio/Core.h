#pragma once
#include <array>
#include <vector>
#include <cstdint>
#include <cmath>
#include <cstring>
#include <algorithm>
inline float radians(float a){return a*.017453292519943295f;}
struct V{
 float X=0,Y=0,Z=0;
 float x()const{return X;} float y()const{return Y;} float z()const{return Z;}
 V operator+(V b)const{return {X+b.X,Y+b.Y,Z+b.Z};}
 V operator-(V b)const{return {X-b.X,Y-b.Y,Z-b.Z};}
 V operator*(float a)const{return {X*a,Y*a,Z*a};}
 V& operator+=(V b){return *this=*this+b;}
 V& operator-=(V b){return *this=*this-b;}
 V cross(V b)const{return {Y*b.Z-Z*b.Y,Z*b.X-X*b.Z,X*b.Y-Y*b.X};}
};
using Pose=std::array<float,184>;
struct Camera{float yaw=0,pitch=0,zoom=1,dx=0,dy=0;};
struct Spin{
 float c,s,d,t;
 Spin(float yaw,float pitch){float y=radians(yaw),p=radians(pitch);c=cosf(y);s=sinf(y);d=cosf(p);t=sinf(p);}
 V operator()(V v,V center)const{v-=center;float z=v.z()*c-v.x()*s;return center+V(v.x()*c+v.z()*s,v.y()*d-z*t,v.y()*t+z*d);}
};
struct Rig {
 static constexpr int N=15551,M=15389,K=177;
#ifdef ASR_GENERAL_SHA256
 static constexpr auto publicHash=ASR_GENERAL_SHA256;
#else
 static constexpr auto publicHash="5fb913baea17c0cb0acca03265d6dfa68eae75f59c4251fc56dab88eb44d9fcc";
#endif
 static constexpr auto hash="ab72250aba9c4f113c58e010a4645e8b8d642f53edf6e30946e0a314556d5856";
 std::vector<int> quads,marks,eye;std::vector<uint32_t> tris,lines;
 std::vector<V> joint,base,delta;

 bool read(const char* data,size_t length){
  if(!data||length!=16+4*(4*M+30+N+12+3*N*(K+1)))return false;
  int header[4];memcpy(header,data,16);if(header[0]!=N||header[1]!=M||header[2]!=K||header[3]!=30)return false;
  auto cur=data+16;
  static_assert(sizeof(V)==12);
  auto get=[&](auto& dst,int n){dst.resize(n);auto size=n*sizeof(dst[0]);memcpy(dst.data(),cur,size);cur+=size;};
  get(quads,M*4);get(marks,30);get(eye,N);get(joint,4);get(base,N);get(delta,N*K);
  for(int i:quads)if(i<0||i>=N)return false;
  for(int i:marks)if(i<0||i>=N)return false;
  for(int e:eye)if(e<0||e>2)return false;
  return cur==data+length;
 }
 static void preset(Pose& a,int i,bool transfer){
  std::fill(a.begin()+12,a.begin()+156,0.f);
  if(transfer)a[i==0||i==7?151:102+i-(i>7)]=1;else if(i)a[11+i]=1;
  if(i>=6&&i<=10){a[152]=a[154]=i==6?-.65f:i==8?.65f:0;a[153]=a[155]=i==9?.65f:i==10?-.65f:0;}
 }
 std::vector<V> eval(const Pose& a,const Camera& cam={},std::vector<V>* joints=nullptr)const{
  auto v=base;V* dst=v.data();
  for(int j=0;j<K;j++){float w=a[j<152?j:j+7];if(w){auto d=delta.data()+j*N;for(int i=0;i<N;i++)dst[i]+=d[i]*w;}}
  Spin l(a[152]*30,-a[153]*22),r(a[154]*30,-a[155]*22),head(a[156]*60,a[157]*38),view(cam.yaw,cam.pitch);
  float roll=radians(a[158]*30),c=cosf(roll),s=sinf(roll);
  auto turn=[&](V x){V d=head(x,joint[1])-joint[1];return view(joint[1]+V(d.x()*c-d.y()*s,d.y()*c+d.x()*s,d.z()),V(0,0,-100));};
  V depth(0,7*a[166],a[4]*4);
  if(joints)*joints={turn(joint[1]),turn(joint[2]+depth+V(7*a[165],0,0)),turn(joint[3]+depth-V(7*a[165],0,0))};
  for(int i=0;i<N;i++){int e=eye[i];if(e)dst[i]=(e==1?l:r)(dst[i],joint[1+e]+depth+V((e==1?7:-7)*a[165],0,0));dst[i]=turn(dst[i]);}
  return v;
 }
};
