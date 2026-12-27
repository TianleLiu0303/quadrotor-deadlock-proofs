// Fixed-step 6-DoF tracking, same physical model as tracking/run_tracking.py.
// Build with g++ -O3 -std=c++11 -fPIC -shared tracker.cpp -o tracker.so
#include <algorithm>
#include <cmath>
#ifdef _WIN32
#define EXPORT extern "C" __declspec(dllexport)
#else
#define EXPORT extern "C"
#endif

namespace {
constexpr double MASS=0.032, G=9.81, MAX_N=0.185, TAU=0.012, DT=0.005;
constexpr double ARM=.046/1.4142135623730950488, YAW=.006, TPI=6.2831853071795864769;
constexpr int SW[3][4]={{1,1,-1,-1},{-1,1,1,-1},{1,-1,1,-1}};

struct V { double x,y,z; };
constexpr V J={1.40e-5,1.40e-5,2.17e-5};
constexpr V grav={0,0,G}, heading={1,0,0};
inline V load(const double* p) {return {p[0],p[1],p[2]};}
inline void put(double* p,V v) {p[0]=v.x;p[1]=v.y;p[2]=v.z;}
inline V operator+(V a,V b){return {a.x+b.x,a.y+b.y,a.z+b.z};}
inline V operator-(V a,V b){return {a.x-b.x,a.y-b.y,a.z-b.z};}
inline V operator*(double a,V b){return {a*b.x,a*b.y,a*b.z};}
inline V operator*(V a,V b){return {a.x*b.x,a.y*b.y,a.z*b.z};}
inline V operator/(V a,V b){return {a.x/b.x,a.y/b.y,a.z/b.z};}
inline V operator/(V a,double b){return {a.x/b,a.y/b,a.z/b};}
inline double dot(V a,V b){return a.x*b.x+a.y*b.y+a.z*b.z;}
inline V cross(V a,V b){return {a.y*b.z-a.z*b.y,a.z*b.x-a.x*b.z,a.x*b.y-a.y*b.x};}
inline void normalize(V v,V u,V &b,V &db){
    double len=std::sqrt(dot(v,v));
    b=v/len; db=(u-dot(b,u)*b)/len;
}
// Columns of R. Helpers implement R^T v, R v and vee(skew(R^T S)).
struct Mat {
    V a,b,c;
    V project(V v)const{return {dot(a,v),dot(b,v),dot(c,v)};}
    V apply(V v)const{return v.x*a+v.y*b+v.z*c;}
    V skew(const Mat& s)const{
        return {.5*(dot(c,s.b)-dot(b,s.c)),.5*(dot(a,s.c)-dot(c,s.a)),.5*(dot(b,s.a)-dot(a,s.b))};
    }
};
inline double qnorm(const double* q){
    return std::sqrt(q[0]*q[0]+q[1]*q[1]+q[2]*q[2]+q[3]*q[3]);
}
inline Mat attitude(const double* q){
    const double n=qnorm(q),w=q[0]/n,x=q[1]/n,y=q[2]/n,z=q[3]/n;
    return {{1-2*(y*y+z*z),2*(x*y+w*z),2*(x*z-w*y)},
            {2*(x*y-w*z),1-2*(x*x+z*z),2*(y*z+w*x)},
            {2*(x*z+w*y),2*(y*z-w*x),1-2*(x*x+y*y)}};
}
struct Env {
    V wind;
    double gain[4];
    Env(double time,int id){
        const double t=TPI*time;
        wind={.060*std::sin(t*.41+(id*.81+.23)),.050*std::sin(t*.33+(id*.81+1.21)),
              .035*std::sin(t*.29+(id*.81+2.44))};
        for(int k=0;k<4;++k)gain[k]=1+.004*std::sin(t*4+(id*1.34+k*1.57));
    }
};
inline int controller(const double* s,const double* ref,const double* measured,const Env& e,double* cmd){
    const Mat R=attitude(s+6);
    const V x=load(ref),v=load(ref+3),a=load(ref+6),j=load(ref+9);
    const V pos=load(measured),ev=load(s+3)-v,w=load(s+10);
    double T=0;
    for(int k=0;k<4;++k)T+=e.gain[k]*s[13+k];
    const V accel=(T/MASS)*R.c-grav+e.wind;
    const V u=a+grav-81.*(pos-x)-15.*ev, du=j-81.*ev-15.*(accel-a);
    Mat B,dB;
    normalize(u,du,B.c,dB.c);
    normalize(cross(B.c,heading),cross(dB.c,heading),B.b,dB.b);
    B.a=cross(B.b,B.c); dB.a=cross(dB.b,B.c)+cross(B.b,dB.c);
    const V target=R.project(B.apply(B.skew(dB)));
    const V moment=.037*R.skew(B)-.00160*(w-target)+cross(w,J*w)-J*cross(w,target);
    const double thrust=MASS*dot(u,R.c);
    int clips=0;
    for(int k=0;k<4;++k){
        // Orthogonal allocation rows give an analytic inverse.
        const double raw=.25*(thrust+SW[0][k]*moment.x/ARM+SW[1][k]*moment.y/ARM+SW[2][k]*moment.z/YAW);
        clips+=(raw<0||raw>MAX_N);
        cmd[k]=std::min(std::max(raw,0.),MAX_N);
    }
    return clips;
}
inline void rhs(const double* s,const double* cmd,const Env& e,double* k){
    double T=0;
    V torque={0,0,0};
    for(int r=0;r<4;++r){
        const double f=s[r+13]*e.gain[r];
        T+=f;
        torque.x+=f*ARM*SW[0][r];torque.y+=f*ARM*SW[1][r];torque.z+=f*YAW*SW[2][r];
        k[13+r]=(cmd[r]-s[r+13])/TAU;
    }
    const V w=load(s+10),q=load(s+7);
    put(k,load(s+3));
    put(k+3,(T/MASS)*attitude(s+6).c-grav+e.wind);
    k[6]=-.5*dot(q,w);
    put(k+7,.5*(s[6]*w+cross(q,w)));
    put(k+10,(torque-cross(w,J*w))/J);
}
inline void rk4(const double* s,double* next,const double* cmd,const Env& a,const Env& b,const Env& c,double h){
    double k1[17],k2[17],k3[17],k4[17],tmp[17];
    rhs(s,cmd,a,k1);
    for(int k=0;k<17;++k)tmp[k]=s[k]+h*.5*k1[k];
    rhs(tmp,cmd,b,k2);
    for(int k=0;k<17;++k)tmp[k]=s[k]+h*.5*k2[k];
    rhs(tmp,cmd,b,k3);
    for(int k=0;k<17;++k)tmp[k]=s[k]+h*k3[k];
    rhs(tmp,cmd,c,k4);
    for(int k=0;k<17;++k) next[k]=s[k]+(h/6)*(k1[k]+2*k2[k]+2*k3[k]+k4[k]);
    const double n=qnorm(next+6);
    for(int k=6;k<10;++k)next[k]/=n;
}
} // namespace

// trace[0] is the true initial state. Only the controller sees noisy positions.
EXPORT int fly6(int ticks,int start_tick,int sub,const double* refs,const double* errors,double* trace){
    const double h=DT/sub;
    int clipped=0;
    for(int id=0;id<6;++id){
        double* s=trace+id*17;
        Env a(start_tick*DT,id);
        double cmd[4]; V filtered={0,0,0},last={0,0,0};
        for(int i=0;i<ticks;++i){
            const double *ref=refs+(i*6+id)*12;
            const V y=load(s)+load(errors+(i*6+id)*3);
            V prediction=filtered;
            if (i>0) {
                const V previousJ=load(ref-6*12+9);
                prediction=filtered+(DT*.5)*(last+load(s+3))-(DT*DT*DT/12)*previousJ;
            }
            filtered=(i==0)?y:.96*prediction+.04*y;
            filtered.z=y.z;
            last=load(s+3);
            double z[3];put(z,filtered);
            clipped+=controller(s,ref,z,a,cmd);
            for(int k=0;k<sub;++k){
                const double t=(start_tick+i)*DT;
                const Env b(t+(k+.5)*h,id),c(t+(k+1)*h,id);
                rk4(s,s+6*17,cmd,a,b,c,h);
                s+=6*17;
                a=c;
            }
        }
    }
    return clipped;
}
