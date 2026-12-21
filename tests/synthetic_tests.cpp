/**
 * @file synthetic_tests.cpp
 * @brief Regression checks for blind solving, known focal lengths and navigation.
 *
 * Measure errors against simulated truth and check that unrelated and ambiguous
 * fields are rejected.
 */

#include "astronomy.h"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <set>

namespace sky {
struct Stats{
    int total=0,solved=0,bad=0;
    long long tp=0,matches=0,visible=0;
    double rot=0,maxRot=0,focal=0,maxFocal=0,rms=0;
    /**
     * @brief Accumulate pointing, focal length and identification errors for one trial.
     *
     * @param[in] solver (`const Solver&`) Solver owning the matched catalog.
     * @param[in] frame (`const Frame&`) Simulated observations and ground truth.
     * @param[in] s (`const Solution&`) Candidate solution under test.
     * @param[in] seed (`unsigned`) Trial seed for failure diagnostics.
     * @param[in] clean (`bool`) Apply the stricter tolerances for noise-free observations.
     *
     * @par Return value
     * None (void).
     */
    void record(const Solver& solver,const Frame& frame,const Solution& s,unsigned seed,bool clean){
        total++;
        for(auto id:frame.truthIds)visible+=id>=0;
        if(!s.solved){std::cout<<"Miss seed "<<seed<<"\n";return;}
        solved++;
        auto& c=s.camera;
        double a=c.orientation.angularDistance(frame.truth.orientation)/degree*3600;
        double f=100*fabs(c.focalPixels/frame.truth.focalPixels-1);
        rot+=a;maxRot=std::max(a,maxRot);focal+=f;maxFocal=std::max(f,maxFocal);rms+=s.rms;
        std::set<size_t> obs,cat;
        int correct=0;
        for(auto& m:s.matches){
            correct+=frame.truthIds.at(m.observedIndex)==solver.catalog().at(m.catalogIndex).id;
            obs.insert(m.observedIndex);cat.insert(m.catalogIndex);
        }
        tp+=correct;matches+=s.matches.size();
        if(!(a<(clean?1:360)&&f<(clean?.001:1)&&correct>=s.matches.size()*(clean?1:.95)&&
             obs.size()==s.matches.size()&&cat.size()==obs.size()&&s.independent>=8&&
             fabs(c.orientation.norm()-1)<1e-12&&!s.localValid&&!s.locationValid)){
            bad++;std::cout<<"Outside tolerance seed "<<seed<<" arcsec "<<a<<" focal % "<<f<<"\n";
        }
    }
    /**
     * @brief Print accumulated solve rates, errors, precision and recall.
     *
     * @param[in] label (`const char*`) Name of the test series.
     *
     * @par Return value
     * None (void).
     */
    void print(const char* label){
        double n=std::max(1,solved);
        std::cout<<label<<" solved "<<solved<<"/"<<total<<" outside tolerance "<<bad
                 <<" mean/max arcsec "<<rot/n<<"/"<<maxRot<<" mean/max focal % "<<focal/n<<"/"<<maxFocal
                 <<" precision "<<double(tp)/std::max(1LL,matches)<<" recall "<<double(tp)/std::max(1LL,visible)
                 <<" mean RMS px "<<rms/n<<std::endl;
    }
};
/**
 * @brief Run synthetic solve and navigation checks against known answers.
 *
 * @param[in] count (`int`) Number of randomized trials requested.
 * @param[in] seed (`unsigned`) Seed for reproducible test data.
 *
 * @return (`int`) Zero when the regression suite passes or one on failure.
 */
int runTests(int count,unsigned seed){
    auto start=std::chrono::steady_clock::now();
    Solver solver(generateCatalog(seed));
    std::cout<<std::setprecision(8)<<"Seed "<<seed<<" indexed "<<solver.patternCount()<<" patterns\n";
    // At J2000 choose a longitude making LST zero. A level east-facing
    // camera has +Y celestial forward and minus the local zenith as camera Y.
    const double jd=2451545.,lat=32.87*degree,lon=79.53938163*degree;
    V zenith(cos(lat),0,sin(lat)),east=V::UnitY();
    M basis;
    basis.col(0)=east.cross(zenith);
    basis.col(1)=-zenith;
    basis.col(2)=east;
    Q attitude(basis);
    auto site=inferSite(attitude,-V::UnitY(),jd);
    auto local=horizontal(attitude,jd,lat,lon);
    auto pole=pointing(Q::Identity());
    Q vertical=Eigen::AngleAxisd(pi/2-lat,V::UnitY())*Q::Identity();
    if(!site.longitudeValid||fabs(site.latitude-lat)>1e-12||fabs(site.longitude-lon)>1e-12||
       !local.azRollValid||fabs(local.azimuth-pi/2)>1e-12||fabs(local.elevation)>1e-12||
       fabs(local.roll)>1e-12||pole.raRollValid||horizontal(vertical,jd,lat,lon).azRollValid){
        std::cerr<<"Navigation regression failed\n";return 1;
    }
    Stats known,blind,noisy;
    Simulation clean;
    clean.noise=clean.dropout=clean.logFluxNoise=0;clean.falseStars=0;
    auto test=[&](Stats& stats,unsigned id,Simulation sim,bool fixed,const Q* q=nullptr){
        Frame frame=simulate(solver.catalog(),id,sim,q);
        Options options;
        if(fixed)options.knownFocal=frame.truth.focalPixels;
        auto s=solver.solve(frame.points,1920,1080,options);
        stats.record(solver,frame,s,id,sim.noise==0);
    };
    for(int i=0;i<5;i++)test(known,seed+40000+i,clean,true);
    known.print("Known");
    for(int i=0;i<8;i++){
        clean.fov=(20+i*10)*degree;
        test(blind,seed+50000+i,clean,false);
    }
    for(double dec:{0.,89.999,-89.999}){
        Q q=Eigen::AngleAxisd(-.001*degree,V::UnitZ())*Eigen::AngleAxisd((90-dec)*degree,V::UnitY());
        test(blind,seed+60000,clean,false,&q);
    }
    blind.print("Blind clean");
    // Exercise a field where initial correspondence errors can bias roll.
    Stats regression;
    Simulation partial;
    partial.noise=1.5;partial.fov=48*degree;
    test(regression,seed+9723,partial,false);
    regression.print("Partial support");
    for(int i=0;i<count;i++){
        Simulation sim;
        sim.noise=.5*(1+i%4);
        sim.fov=(20+(i*37)%71)*degree;
        test(noisy,seed+1+i,sim,false);
    }
    noisy.print("Blind noisy");
    int fp=0,neg=0;
    auto reject=[&](const Observations& o){
        neg++;fp+=solver.solve(o,1920,1080).solved;
    };
    reject({});
    for(int j=0;j<40;j++){
        Simulation s;s.dropout=1;s.falseStars=50+j*20;
        reject(simulate({},seed+70000+j,s).points);
    }
    auto other=generateCatalog(seed+90000);
    for(int j=0;j<12;j++)reject(simulate(other,seed+80000+j,clean).points);
    // Adversarial cases: a real seed with unrelated support, and mirrored frames.
    for(int i=0;i<10;i++){
        auto o=simulate(solver.catalog(),seed+100000+i,clean).points;
        for(auto& p:o)p.x=1919.999999-p.x;
        reject(o);
        auto seedOnly=simulate(solver.catalog(),seed+110000+i,clean).points;
        seedOnly.resize(4);
        Simulation clutter;clutter.falseStars=80;
        for(auto p:simulate({},seed+120000+i,clutter).points){
            p.brightness=0;seedOnly.push_back(p);
        }
        reject(seedOnly);
    }
    Catalog twins;
    Observations points;
    Camera cam;cam.focalPixels=1700;
    for(auto& a:solver.catalog()){
        if(a.direction.z()<.985)continue;
        double x,y;
        if(!cam.project(a.direction,x,y))continue;
        points.push_back({x,y,10-a.magnitude});
        twins.push_back(a);
        auto b=a;b.id+=100000;b.direction=V(a.direction.x(),-a.direction.y(),-a.direction.z());
        twins.push_back(b);
        if(points.size()==25)break;
    }
    auto ambiguous=Solver(twins).solve(points,1920,1080);
    neg++;fp+=ambiguous.solved;
    std::cout<<"Negative false accepts "<<fp<<"/"<<neg<<" ambiguous detected "<<ambiguous.ambiguous
             <<" total seconds "<<std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()<<std::endl;
    return regression.bad||fp||!ambiguous.ambiguous||known.solved!=known.total||blind.solved!=blind.total||
           known.bad||blind.bad||noisy.bad||noisy.solved<.9*count;
}
}



