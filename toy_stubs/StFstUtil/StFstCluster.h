#pragma once
struct StFstCluster { int key,disk,wedge,sensor,apv; float r,phi,q,e; int type; int n=0,nr=0,np=0,tb=0; unsigned short truth=0;
 StFstCluster(int k,int d,int w,int s,int a,float r_,float p,float q_,float e_,int t):key(k),disk(d),wedge(w),sensor(s),apv(a),r(r_),phi(p),q(q_),e(e_),type(t){}
 float getMeanRStrip() const{return r;} float getMeanPhiStrip() const{return phi;} float getTotCharge() const{return q;} float getTotChargeErr() const{return e;}
 unsigned char getMaxTimeBin() const{return tb;} unsigned char getNRawHits() const{return n;} unsigned char getNRawHitsR() const{return nr;} unsigned char getNRawHitsPhi() const{return np;}
 unsigned short getIdTruth() const{return truth;} unsigned char getApv() const{return apv;}
 void setMeanRStrip(float x){r=x;} void setMeanPhiStrip(float x){phi=x;} void setTotCharge(float x){q=x;} void setTotChargeErr(float x){e=x;} void setApv(int x){apv=x;}
 void setNRawHits(int x){n=x;} void setNRawHitsR(int x){nr=x;} void setNRawHitsPhi(int x){np=x;} void setMaxTimeBin(int x){tb=x;} void setIdTruth(unsigned short x){truth=x;} };
