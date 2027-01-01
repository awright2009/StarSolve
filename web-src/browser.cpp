/** @file browser.cpp
 * @brief Detect light sources in browser RGBA frames and run the native blind solvers.
 */
#include "astronomy.h"
#include "deep.h"
#include "objects.h"
#include <opencv2/imgproc.hpp>
#include <emscripten.h>
#include <algorithm>
#include <fstream>
#include <memory>
#include <sstream>
#include <iomanip>
using namespace sky;
namespace {
cv::Mat decode(const unsigned char* pixels,int w,int h){
    cv::Mat bgr;
    cv::cvtColor(cv::Mat(h,w,CV_8UC4,const_cast<unsigned char*>(pixels)),bgr,cv::COLOR_RGBA2BGR);
    return bgr;
}
std::unique_ptr<Solver> wide;
std::string result;
}
/** @brief Solve a single frame in the browser worker.
 * @param[in] pixels RGBA8 image buffer.
 * @param[in] w,h Frame size.
 * @param[in] deep Nonzero for the deep catalog.
 * @param[in] lens Fit lens distortion in wide mode.
 * @param[in] flags Bit mask for planets (1), unknowns (2), aircraft (4),
 * supplied midpoint (8) and camera clock (16).
 * @param[in] utcMs Exposure midpoint in Unix milliseconds when bit 8 is set.
 * @param[in] prior Earlier RGBA8 frame of the same size or nullptr.
 * @return Pointer to JSON valid until the next call.
 */
extern "C" EMSCRIPTEN_KEEPALIVE const char* solve_frame(const unsigned char* pixels,int w,int h,int deep,int lens,int flags,double utcMs,const unsigned char* prior){
    try{
        if(w<32||h<32||w>4096||h>4096||w*h>9000000)throw std::runtime_error("size");
        Photo image(decode(pixels,w,h));
        auto obs=deep?detectPeaks(image.gray):image.detect();
        Solution s;DeepResult narrow;
        if(obs.size()>=12){
            if(deep){
                narrow=solveDeep("/stars/deep.bin",obs,w,h,false);
                s=narrow.solution;
            }else{
                if(!wide){
                    std::vector<char> buf(1024*1024);
                    std::ifstream in;
                    in.rdbuf()->pubsetbuf(buf.data(),buf.size());
                    in.open("/stars/hipparcos.bin",std::ios::binary);
                    wide=std::make_unique<Solver>(in);
                }
                Options opt;opt.minFov=8*degree;opt.maxBright=14;opt.gate=3;opt.fitLens=lens;
                s=wide->solve(obs,w,h,opt);
            }
        }
        std::ostringstream out;
        out<<std::setprecision(12)<<"{\"detected\":"<<obs.size()<<",\"status\":\""<<(s.solved?"verified":s.ambiguous?"ambiguous":"unsolved")<<"\"";
        if(s.solved){
            auto c=s.camera;auto pos=pointing(c.orientation);
            auto span=[&](bool hor){
                ObservedStar l{c.cx,c.cy,0},r=l;
                if(hor){l.x=-.5;r.x=w-.5;}else{l.y=-.5;r.y=h-.5;}
                return angle(c.ray(l),c.ray(r))/degree;
            };
            out<<",\"dec\":"<<pos.dec/degree<<",\"rms\":"<<s.rms<<",\"fov\":["<<span(true)<<","<<span(false)<<"],\"focal\":"<<c.focalPixels;
            if(pos.raRollValid)out<<",\"ra\":"<<pos.ra/degree<<",\"roll\":"<<pos.roll/degree;
            out<<",\"matches\":[";
            const auto& catalog=deep?narrow.stars:wide->catalog();
            bool first=true;
            for(auto m:s.matches){
                auto& o=obs[m.observedIndex];auto& star=catalog[m.catalogIndex];
                if(!first)out<<",";
                first=false;
                out<<"{\"x\":"<<o.x<<",\"y\":"<<o.y<<",\"id\":"<<star.id<<",\"name\":"<<std::quoted(star.name)<<",\"mag\":"<<star.magnitude<<",\"residual\":"<<m.residual<<"}";
            }
            double jd=0;
            const char* source="disabled";
            if(flags&1){
                if(flags&8){
                    jd=2440587.5+utcMs/86400000.;
                    source=(flags&16)?"camera":"explicit";
                }else{
                    jd=photoTime("/frame.jpg");
                    source=jd?"EXIF":"unavailable";
                }
            }
            auto markers=identifyRaster(image,s,obs,jd,flags&2,
                            (flags&4)&&prior?decode(prior,w,h):cv::Mat(),flags&4);
            out<<"],\"planet_time_source\":"<<std::quoted(source)<<",\"planet_jd\":";
            if(jd)out<<std::setprecision(16)<<jd;else out<<"null";
            out<<",\"objects\":[";
            first=true;
            for(const auto& m:markers){
                if(!first)out<<",";
                first=false;
                out<<"{\"kind\":"<<std::quoted(m.kind)<<",\"name\":"<<std::quoted(m.name)
                   <<",\"source_x\":"<<m.point.x<<",\"source_y\":"<<m.point.y
                   <<",\"radius\":"<<m.radius;
                if(m.flashes)out<<",\"flash_count\":"<<m.flashes<<",\"trail_segment_px\":["
                               <<m.start.x<<","<<m.start.y<<","<<m.end.x<<","<<m.end.y<<"]";
                if(m.error>=0)out<<",\"projection_error_px\":"<<m.error;
                out<<"}";
            }
            out<<"]";
        }
        out<<"}";result=out.str();
    }catch(const std::exception&){result="{\"error\":\"Could not read the catalog or solve this frame.\"}";}
    return result.c_str();
}
