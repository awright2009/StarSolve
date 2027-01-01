/** @file browser.cpp
 * @brief Detect light sources in browser RGBA frames and run the native blind solvers.
 */
#include "astronomy.h"
#include "deep.h"
#include <emscripten.h>
#include <algorithm>
#include <fstream>
#include <memory>
#include <sstream>
#include <iomanip>
using namespace sky;
namespace {
/** @brief Approximate a Gaussian background by three separable box passes.
 * @param[in,out] a Row-major luminance samples.
 * @param[in] w,h Frame dimensions in pixels.
 * @return Nothing.
 */
void smooth(std::vector<float>& a,int w,int h){
    std::vector<float> tmp(a.size());
    for(int pass=0;pass<6;pass++){
        int n=pass%2?h:w, step=pass%2?w:1;
        for(int line=0;line<(pass%2?w:h);line++){
            int base=pass%2?line:line*w;
            auto sample=[&](int i){return a[base+std::clamp(i,0,n-1)*step];};
            double sum=0;
            for(int i=-14;i<=14;i++)sum+=sample(i);
            for(int i=0;i<n;i++){
                tmp[base+i*step]=float(sum/29);
                sum+=sample(i+15)-sample(i-14);
            }
        }
        a.swap(tmp);
    }
}
/** @brief Find flux-weighted centroids using islands for wide fields or local maxima for deep fields.
 * @param[in] a Background-subtracted luminance.
 * @param[in] w,h Pixel dimensions.
 * @param[in] deep Use the narrow-field detector.
 * @return Brightest valid observations in descending order.
 */
Observations detect(const std::vector<float>& a,int w,int h,bool deep){
    Observations out;
    if(deep){
        for(int y=12;y<h-12;y++)for(int x=12;x<w-12;x++){
            int k=y*w+x; double peak=a[k];
            if(peak<=12)continue;
            bool top=true;
            for(int i=-4;i<=4&&top;i++)for(int j=-4;j<=4;j++)
                if(a[k+i*w+j]>peak){top=false;break;}
            if(!top)continue;
            double sum=0,dx=0,dy=0;
            for(int i=-5;i<=5;i++)for(int j=-5;j<=5;j++){
                double v=std::max(0.,a[k+i*w+j]-std::max(6.,peak*.08));
                dx+=v*j;dy+=v*i;sum+=v;
            }
            if(sum>=120&&dx*dx+dy*dy<=5*sum*sum)out.push_back({x+dx/sum,y+dy/sum,sum,3});
        }
    }else{
        std::vector<float> sample;
        for(int y=0;y<h;y+=3)for(int x=0;x<w;x+=3)sample.push_back(a[y*w+x]);
        auto median=[&](){auto i=sample.begin()+sample.size()/2;std::nth_element(sample.begin(),i,sample.end());return *i;};
        double bg=median();
        for(auto& v:sample)v=std::abs(v-bg);
        double threshold=bg+5*std::max(.5,1.4826*median());
        std::vector<unsigned char> mask(a.size());
        for(size_t i=0;i<a.size();i++)mask[i]=a[i]>threshold;
        std::vector<int> queue;
        for(int k=0;k<w*h;k++)if(mask[k]){
            queue.clear();queue.push_back(k);mask[k]=0;
            double sum=0,xs=0,ys=0,xx=0,yy=0,xy=0;
            int l=w,r=0,t=h,b=0;
            for(size_t n=0;n<queue.size();n++){
                int p=queue[n],x=p%w,y=p/w;
                l=std::min(l,x);r=std::max(r,x);t=std::min(t,y);b=std::max(b,y);
                double v=a[p]-bg;
                sum+=v;xs+=x*v;ys+=y*v;xx+=x*x*v;yy+=y*y*v;xy+=x*y*v;
                for(int i=std::max(0,y-1);i<=std::min(h-1,y+1);i++)
                    for(int j=std::max(0,x-1);j<=std::min(w-1,x+1);j++)
                        if(mask[i*w+j]){mask[i*w+j]=0;queue.push_back(i*w+j);}
            }
            if(queue.size()<3||queue.size()>1200||!l||!t||r==w-1||b==h-1)continue;
            if(r-l+1>3*(b-t+1)||b-t+1>3*(r-l+1))continue;
            xs/=sum;ys/=sum;xx=xx/sum-xs*xs;yy=yy/sum-ys*ys;xy=xy/sum-xs*ys;
            if(hypot(xx-yy,2*xy)<=.87*(xx+yy))out.push_back({xs,ys,sum,sqrt(queue.size()/pi)});
        }
    }
    std::sort(out.begin(),out.end(),[](auto& a,auto& b){return a.brightness>b.brightness;});
    if(out.size()>(deep?1200:1000))out.resize(deep?1200:1000);
    return out;
}
std::unique_ptr<Solver> wide;
std::string result;
}
/** @brief Solve a single frame in the browser worker.
 * @param[in] pixels RGBA8 image buffer.
 * @param[in] w,h Frame size.
 * @param[in] deep Nonzero for the deep catalog.
 * @param[in] lens Fit lens distortion in wide mode.
 * @return Pointer to JSON valid until the next call.
 */
extern "C" EMSCRIPTEN_KEEPALIVE const char* solve_frame(const unsigned char* pixels,int w,int h,int deep,int lens){
    try{
        if(w<32||h<32||w>4096||h>4096||w*h>9000000)throw std::runtime_error("size");
        std::vector<float> a(w*h);
        auto gray=[&](int i){auto p=pixels+4*i;return (77*p[0]+150*p[1]+29*p[2])/256.f;};
        for(int i=0;i<w*h;i++)a[i]=gray(i);
        smooth(a,w,h);
        for(int i=0;i<w*h;i++)a[i]=gray(i)-a[i];
        auto obs=detect(a,w,h,deep);
        a.clear();a.shrink_to_fit();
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
            out<<"]";
        }
        out<<"}";result=out.str();
    }catch(const std::exception&){result="{\"error\":\"Could not read the catalog or solve this frame.\"}";}
    return result.c_str();
}
