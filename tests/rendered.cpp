/**
 * @file rendered.cpp
 * @brief End-to-end tests using rendered star images and negative controls.
 *
 * Exercise rendering, image detection and blind solving together and compare the
 * estimated pose and identifications with known truth.
 */

#include "imaging.h"
#include <filesystem>
#include <iostream>
#include <chrono>
#include <set>
namespace sky {
// Image-only solve. Ground truth is used after detection to score isolated
// centroids. Merged sources that cannot be associated uniquely count as misses.
/**
 * @brief Measure pose and identification accuracy on rendered frames.
 *
 * @param[in] count (`int`) Number of positive frames.
 * @param[in] seed (`unsigned`) Seed for reproducible catalog and image generation.
 *
 * @return (`int`) Zero on success or one for a false acceptance, excessive error or solve rate below 90 percent.
 */
int runRendered(int count,unsigned seed){
    Solver solver(generateCatalog(seed));
    auto begin=std::chrono::steady_clock::now();
    namespace fs=std::filesystem;
    auto path=fs::temp_directory_path()/("StarSolve-"+std::to_string(begin.time_since_epoch().count())+".png");
    int solved=0,negative=0,bad=0;
    long long real=0,matches=0,correct=0;
    double err=0,focal=0,rms=0;
    for(int i=0;i<count+5;i++){
        Simulation sim;
        bool blank=i>=count;
        sim.noise=.5+(i%4)*.5;
        sim.fov=(30+(i*37)%61)*degree;
        if(blank){sim.dropout=1;sim.falseStars=30;}
        auto frame=simulate(solver.catalog(),seed+1+i,sim);
        render(frame,seed+i,path.string(),40,50);
        Photo image(path.string());
        fs::remove(path);
        auto points=image.detect();
        auto s=solver.solve(points,image.gray.cols,image.gray.rows);
        if(blank){negative+=s.solved;continue;}
        for(auto id:frame.truthIds)real+=id>=0;
        if(!s.solved){std::cout<<"Image miss seed "<<seed+1+i<<"\n";continue;}
        solved++;
        double angleError=s.camera.orientation.angularDistance(frame.truth.orientation)*3600/degree;
        double f=100*fabs(s.camera.focalPixels/frame.truth.focalPixels-1);
        err+=angleError;focal+=f;rms+=s.rms;
        matches+=s.matches.size();
        std::set<size_t> used;
        int hits=0;
        for(auto m:s.matches){
            const auto& p=points[m.observedIndex];
            double best=2;
            size_t found=frame.points.size();
            for(size_t j=0;j<frame.points.size();j++){
                auto& t=frame.points[j];
                double d=hypot(p.x-t.x,p.y-t.y);
                if(d<best){best=d;found=j;}
            }
            if(found<frame.points.size()&&used.insert(found).second&&
               frame.truthIds[found]==solver.catalog()[m.catalogIndex].id)hits++;
        }
        correct+=hits;
        if(angleError>360||f>1||hits<.94*s.matches.size())bad++;
    }
    double n=std::max(1,solved);
    std::cout<<"Rendered seed "<<seed<<" solved "<<solved<<"/"<<count<<" outside tolerance "<<bad
             <<" mean arcsec "<<err/n<<" mean focal % "<<focal/n<<" mean RMS px "<<rms/n
             <<" precision "<<double(correct)/std::max(1LL,matches)<<" recall "<<double(correct)/std::max(1LL,real)
             <<" negative false accepts "<<negative<<"/5 seconds "
             <<std::chrono::duration<double>(std::chrono::steady_clock::now()-begin).count()<<"\n";
    return negative||bad||solved<.9*count;
}
}
