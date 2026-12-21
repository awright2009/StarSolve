#pragma once
#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <string>
#include <vector>
#include <array>
#include <cstdint>
#include <cmath>
#include <algorithm>

namespace sky {
using V=Eigen::Vector3d;
using Q=Eigen::Quaterniond;
using M=Eigen::Matrix3d;
constexpr double pi=3.14159265358979323846, degree=pi/180;
struct CatalogStar { uint32_t id; std::string name; V direction; double magnitude; };
struct ObservedStar { double x,y,brightness,radius=1; };
using Catalog=std::vector<CatalogStar>;
using Observations=std::vector<ObservedStar>;
struct Match { size_t observedIndex,catalogIndex; double residual; };
struct Camera {
    Q orientation=Q::Identity(); // Hamilton, active camera -> celestial
    double focalPixels=1,cx=0,cy=0,k1=0;
    int parity=1;
    int width=1920,height=1080;
    Camera(int w=1920,int h=1080):cx((w-1)*.5),cy((h-1)*.5),width(w),height(h){}
    V ray(const ObservedStar& p)const{
        double x=parity*(p.x-cx)/focalPixels,y=(p.y-cy)/focalPixels;
        double r=hypot(x,y),u=r;
        if(k1!=0&&r>0){
            for(int i=0;i<12;i++){
                double t=k1*u*u;
                if(1+3*t<=0)throw std::domain_error("Non-invertible lens");
                u-=(u*(1+t)-r)/(1+3*t);
            }
            x*=u/r;y*=u/r;
        }
        return V(x,y,1).normalized();
    }
    bool pixel(const V& p,double& x,double& y)const{
        if(p.z()<=0)return false;
        double a=p.x()/p.z(),b=p.y()/p.z();
        double t=k1*(a*a+b*b);
        if(1+3*t<=0)return false;
        x=cx+parity*focalPixels*a*(1+t);y=cy+focalPixels*b*(1+t);
        return std::isfinite(x)&&std::isfinite(y);
    }
    bool project(V s,double& x,double& y)const{
        V p=orientation.conjugate()*s;
        if(!pixel(p,x,y))return false;
        return x>=0&&y>=0&&x<width&&y<height;
    }
    double fov(int n)const{return 2*atan(n/(2*focalPixels));}
};
inline double angle(const V&a,const V&b){return atan2(a.cross(b).norm(),a.dot(b));}
struct Solution {
    Camera camera;
    std::vector<Match> matches;
    double rms=0;
    bool solved=false,ambiguous=false,localValid=false,locationValid=false;
    int parity=1,quads=0,candidates=0,independent=0;
    double logChance=0;
};
struct Options {
    double knownFocal=0,minFov=15*degree,maxFov=100*degree;
    int maxBright=11;
    double gate=6;
    bool fitLens=false;
};
struct Pattern {std::array<int,4> ids; std::array<float,6> distances;};
class Solver {
    Catalog stars;
    std::vector<Pattern> patterns;
    void build(size_t,size_t,int);
public:
    explicit Solver(Catalog,bool narrow=false);
    explicit Solver(std::istream&);
    void save(std::ostream&)const;
    Solution solve(const Observations&,int width,int height,Options opt={})const;
    size_t patternCount()const{return patterns.size();}
    const Catalog& catalog()const{return stars;}
};
struct Simulation {
    double fov=60*degree,noise=.5,dropout=.2,logFluxNoise=.18,distortion=0,dx=0,dy=0;
    int falseStars=10;
};
struct Frame {
    Camera truth;
    Observations points;
    std::vector<int64_t> truthIds; // -1 for clutter
};
Catalog generateCatalog(unsigned seed,int n=10000);
Frame simulate(const Catalog&,unsigned seed,Simulation,const Q* attitude=nullptr);
int runTests(int,unsigned);
}



