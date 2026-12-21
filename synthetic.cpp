/**
 * @file synthetic.cpp
 * @brief Repeatable synthetic catalogs and simulated star observations.
 *
 * An independent projection model produces detections and truth IDs for checking
 * pointing, matching and robustness to clutter.
 */

#include "sky.h"
#include <random>
namespace sky {
/**
 * @brief Sample random stellar directions and magnitudes across the sphere.
 *
 * @param[in] seed (`unsigned`) Random number seed.
 * @param[in] n (`int`) Number of stars to generate.
 *
 * @return (`Catalog`) Synthetic stars sorted brightest first.
 */
Catalog generateCatalog(unsigned seed,int n){
    Catalog c;
    std::mt19937 rng(seed);
    auto u=[&](){return (rng()+.5)/4294967296.;};
    for(int i=0;i<n;++i){
        double z=2*u()-1,t=2*pi*u(),r=sqrt(1-z*z);
        c.push_back({uint32_t(100000+i),"S"+std::to_string(i),V(r*cos(t),r*sin(t),z),6*pow(u(),.25)});
    }
    std::sort(c.begin(),c.end(),[](const CatalogStar&a,const CatalogStar&b){return a.magnitude<b.magnitude;});
    return c;
}
/**
 * @brief Project stars with simulated noise, dropout, distortion and false detections.
 *
 * @param[in] c (`const Catalog&`) Source stars.
 * @param[in] seed (`unsigned`) Random number seed.
 * @param[in] s (`Simulation`) Field of view, projection offsets and noise settings.
 * @param[in] attitude (`const Q*`) Optional camera orientation, or null for a random rotation.
 *
 * @return (`Frame`) Camera truth and brightness-ranked observations with corresponding truth IDs.
 */
Frame simulate(const Catalog& c,unsigned seed,Simulation s,const Q* attitude){
    std::mt19937 rng(seed);
    auto u=[&](){return (rng()+.5)/4294967296.;};
    auto gaussian=[&](){double a=u(),b=u();return sqrt(-2*log(a))*cos(2*pi*b);};
    Frame f;
    auto& cam=f.truth;
    double w=gaussian(),x=gaussian(),y=gaussian(),z=gaussian();
    cam.orientation=attitude?attitude->normalized():Q(w,x,y,z).normalized();
    cam.focalPixels=.5*cam.width/tan(s.fov/2);
    cam.cx+=s.dx;cam.cy+=s.dy;
    std::vector<std::pair<ObservedStar,int64_t>> obs;
    // Independent forward model, without calling Camera::project.
    for(auto& a:c){
        V p=cam.orientation.toRotationMatrix().transpose()*a.direction;
        if(p.z()<=0)continue;
        double i=p.x()/p.z(),j=p.y()/p.z(),k=1+s.distortion*(i*i+j*j);
        double px=cam.cx+cam.focalPixels*i*k+s.noise*gaussian();
        double py=cam.cy+cam.focalPixels*j*k+s.noise*gaussian();
        if(px<0||py<0||px>=cam.width||py>=cam.height||u()<s.dropout)continue;
        obs.push_back({{px,py,pow(10.,-.4*a.magnitude)*exp(s.logFluxNoise*gaussian())},a.id});
    }
    for(int i=0;i<s.falseStars;++i)
        obs.push_back({{cam.width*u(),cam.height*u(),pow(10.,-2.4*pow(u(),.25))},-1});
    std::sort(obs.begin(),obs.end(),[](const auto&a,const auto&b){return a.first.brightness>b.first.brightness;});
    for(auto& t:obs){f.points.push_back(t.first);f.truthIds.push_back(t.second);}
    return f;
}
}
