/** @file objects.cpp
 * @brief Offline time extraction, planet matching and fixed-camera light motion.
 */
#include "objects.h"
#include "navigation.h"
#include "third_party/engine/astronomy.h"
#include <opencv2/imgproc.hpp>
#include <fstream>
#include <algorithm>
namespace sky {
namespace {
/** @brief Find thin colored tracks with repeated, aligned white flashes.
 * @param[in] im Original 8-bit BGR image in sensor coordinates.
 * @param[in] prior Optional earlier frame used to veto stationary lights.
 * @param[out] marks Receives one candidate per distinct supported track.
 */
void findTrails(const cv::Mat& im,const cv::Mat& prior,std::vector<Marker>& marks){
    using P=cv::Point2f;
    const int minLength=std::max(120,std::min(im.cols,im.rows)/20);
    for(int channel:{2,1}){
        auto color=[channel](cv::Vec3b p){
            int background=std::max(p[0],p[3-channel]);
            return p[channel]>background+24&&p[channel]>1.4*background&&p[channel]>=50;
        };
        cv::Mat mask(im.size(),CV_8U);
        for(int y=0;y<im.rows;y++){
            auto row=im.ptr<cv::Vec3b>(y);
            auto dst=mask.ptr<uchar>(y);
            auto old=prior.empty()?nullptr:prior.ptr<cv::Vec3b>(y);
            for(int x=0;x<im.cols;x++)
                dst[x]=color(row[x])&&(!old||!color(old[x]))?255:0;
        }
        int count=cv::countNonZero(mask);
        // Remove wide connected color patches before allocating a Hough accumulator.
        if(count>im.total()/100){
            cv::Mat broad;
            cv::morphologyEx(mask,broad,cv::MORPH_OPEN,cv::getStructuringElement(cv::MORPH_RECT,{11,11}));
            cv::dilate(broad,broad,cv::getStructuringElement(cv::MORPH_RECT,{15,15}));
            cv::subtract(mask,broad,mask);
            count=cv::countNonZero(mask);
        }
        if(count<minLength/2||count>im.total()/40)continue;
        std::vector<cv::Vec4i> lines;
        cv::HoughLinesP(mask,lines,1,CV_PI/1800,std::max(30,minLength/3),minLength,18);
        auto length=[](cv::Vec4i v){return std::hypot(v[2]-v[0],v[3]-v[1]);};
        std::sort(lines.begin(),lines.end(),[&](auto a,auto b){return length(a)>length(b);});
        if(lines.size()>48)lines.resize(48);
        for(auto v:lines){
            P a(v[0],v[1]),b(v[2],v[3]),mid=(a+b)*.5f;
            float len=float(length(v));
            P axis=(b-a)/len,normal(-axis.y,axis.x);
            bool duplicate=false;
            for(auto& m:marks)if(m.flashes && std::abs((m.point-mid).dot(normal))<24
                && std::abs((m.end-m.start).dot(normal))<.05*cv::norm(m.end-m.start))duplicate=true;
            if(duplicate)continue;
            // Check continuity and reject broad colored foreground or sky gradients.
            int hits=0,wide=0;
            std::vector<int> profile,paint;
            int pad=int(std::min(len,1400.f));
            for(int t=-pad;t<=int(len)+pad;t++){
                P p=a+axis*float(t);
                int light=0;
                bool on=false,side=false;
                for(int k=-12;k<=12;k++){
                    cv::Point q=p+normal*float(k);
                    if(!cv::Rect({},im.size()).contains(q))continue;
                    if(mask.at<uchar>(q)){
                        if(std::abs(k)<=4)on=true;
                        if(std::abs(k)>=10)side=true;
                    }
                    auto c=im.at<cv::Vec3b>(q);
                    if(std::abs(k)<=(minLength>150?12:3))light=std::max(light,int(std::min({c[0],c[1],c[2]})));
                }
                if(t>=0&&t<=len){hits+=on;wide+=side;}
                profile.push_back(light);
                paint.push_back(on);
            }
            if(hits<len*.65||wide>len*.22)continue;
            // Require three distinct flashes with similar separation. Close short
            // gaps from JPEG noise and discard isolated star-sized impulses.
            auto sample=profile;
            auto center=sample.begin()+sample.size()/2;
            std::nth_element(sample.begin(),center,sample.end());
            // Test bright strobes first, then fainter flashes on dark backgrounds.
            for(int threshold:{180,std::max(68,*center+30)}){
                std::vector<int> widths;
                std::vector<int> peaks;
                int first=-1,last=-1;
                for(int t=0;t<int(profile.size())+4;t++){
                    if(t<int(profile.size())&&profile[t]>=threshold){
                        if(first<0)first=t;
                        last=t;
                    }else if(first>=0&&t-last>3){
                        // An unrelated star beside an uninterrupted colored line is weak evidence.
                        int covered=std::count(paint.begin()+first,paint.begin()+last+1,1);
                        if(covered<(last-first+1)*.7&&last-first>=5&&last-first<len*.3f){
                            peaks.push_back((first+last)/2-pad);
                            widths.push_back(last-first+1);
                        }
                        first=-1;
                    }
                }
                bool anchored=false;
                int flashes=0,until=-1,low=0,high=int(len);
                for(int i=2;i<int(peaks.size());i++){
                    int d=peaks[i]-peaks[i-1],e=peaks[i-1]-peaks[i-2];
                    if(std::min(d,e)<24||std::abs(d-e)>.2*std::max(d,e))continue;
                    auto w=std::minmax({widths[i-2],widths[i-1],widths[i]});
                    if(w.second>2*w.first||w.second>.65*std::min(d,e))continue;
                    if(peaks[i]<-len*.55||peaks[i-2]>len*1.55)continue;
                    if(peaks[i]>=-d&&peaks[i-2]<=len+d)anchored=true;
                    low=std::min(low,peaks[i-2]);
                    high=std::max(high,peaks[i]);
                    flashes+=i-std::max(until,i-3);
                    until=i;
                }
                if(!anchored||flashes<3)continue;
                b=a+axis*float(high);
                a+=axis*float(low);
                mid=(a+b)*.5f;
                marks.push_back({"suspected_plane",channel==2?"Plane? red trail":"Plane? green trail",
                                 mid,20,-1,a,b,flashes});
                break;
            }
        }
    }
}

/** @brief Read only EXIF time tags from one bounded APP1 segment. */
struct Exif {
    std::string b;
    bool le;
    unsigned get(size_t i,size_t n=2)const{
        if(i>b.size()||n>b.size()-i)throw std::out_of_range("EXIF");
        unsigned r=0;
        for(size_t k=0;k<n;k++)r=(r<<8)|static_cast<unsigned char>(b[i+(le?n-1-k:k)]);
        return r;
    }
    size_t field(size_t base,unsigned id,unsigned type,unsigned count=1)const{
        auto n=get(base);
        for(size_t k=0;k<n;k++){
            size_t i=base+2+12*k;
            if(get(i)==id&&get(i+2)==type&&get(i+4,4)==count)return get(i+8,4);
        }
        return 0;
    }
    double time(){
        le=b.substr(0,2)=="II";
        if((!le&&b.substr(0,2)!="MM")||get(2)!=42)return 0;
        auto sub=field(get(4,4),0x8769,4);
        if(!sub)return 0;
        auto date=field(sub,0x9003,2,20),tz=field(sub,0x9011,2,7);
        if(!date||!tz)return 0;
        auto iso=b.substr(date,19);
        if(iso.size()!=19||iso[4]!=':'||iso[7]!=':'||iso[10]!=' ')return 0;
        iso[4]=iso[7]='-';iso[10]='T';
        double duration=0;
        size_t ex=field(sub,0x829a,5);
        if(ex&&get(ex+4,4))duration=double(get(ex,4))/get(ex+4,4);
        if(duration>86400)return 0;
        return julian(iso+b.substr(tz,6))+duration/172800.;
    }
};
/** @brief Extract compact red or green light centroids from the source raster. */
std::vector<cv::Point2f> lights(const cv::Mat& im,int channel){
    cv::Mat mask(im.size(),CV_8U);
    for(int y=0;y<im.rows;y++){
        auto src=im.ptr<cv::Vec3b>(y);auto dst=mask.ptr<uchar>(y);
        for(int x=0;x<im.cols;x++){
            auto p=src[x];
            int v=p[channel],other=std::max(p[0],p[3-channel]);
            dst[x]=v>=75&&v>1.35*other+20?255:0;
        }
    }
    std::vector<std::vector<cv::Point>> contours;
    cv::findContours(mask,contours,cv::RETR_EXTERNAL,cv::CHAIN_APPROX_SIMPLE);
    std::vector<cv::Point2f> out;
    for(auto& c:contours){
        auto r=cv::boundingRect(c);
        if(r.width<=36&&r.height<=36&&cv::countNonZero(mask(r))>=3)
            out.emplace_back(r.x+(r.width-1)*.5f,r.y+(r.height-1)*.5f);
        if(out.size()>200)return {}; // Dense colored clutter is ambiguous.
    }
    return out;
}
}
double photoTime(const std::string& path){
    try{
        std::ifstream f(path,std::ios::binary);
        if(f.get()!=255||f.get()!=216)return 0;
        for(int i=0;i<128&&f.get()==255;i++){
            int tag=f.get();
            if(tag==218||tag==217||tag<0)break;
            int n=f.get()*256;n+=f.get()-2;
            if(n<0)break;
            std::string bytes(n,'\0');
            if(!f.read(bytes.data(),n))break;
            if(tag==225&&bytes.compare(0,6,"Exif\0\0",6)==0)return Exif{bytes.substr(6),false}.time();
        }
    }catch(const std::exception&){return 0;}
    return 0;
}
#ifndef __EMSCRIPTEN__
std::vector<Marker> identify(const Photo& image,const Solution& s,const Observations& obs,
                             double jd,bool unknown,const std::string& previous,bool trails){
    if(!s.solved||s.ambiguous)return {};
    return identifyRaster(image,s,obs,jd,unknown,previous.empty()?cv::Mat():Photo(previous).color,trails);
}
#endif
std::vector<Marker> identifyRaster(const Photo& image,const Solution& s,const Observations& obs,
                                   double jd,bool unknown,const cv::Mat& previous,bool trails){
    std::vector<Marker> marks;
    if(!s.solved||s.ambiguous)return marks;
    std::vector<bool> used(obs.size());
    for(auto& m:s.matches)used[m.observedIndex]=true;
    std::vector<cv::Point2f> pixels;
    for(auto& o:obs)pixels.push_back(image.sourcePoint(o.x,o.y));
    if(jd){
        auto time=Astronomy_TimeFromDays(jd-2451545.);
        for(auto body:{BODY_MERCURY,BODY_VENUS,BODY_MARS,BODY_JUPITER,BODY_SATURN,BODY_URANUS,BODY_NEPTUNE}){
            auto pos=Astronomy_GeoVector(body,time,NO_ABERRATION);
            double x,y;
            if(pos.status!=ASTRO_SUCCESS||!s.camera.project(V(pos.x,pos.y,pos.z).normalized(),x,y))continue;
            // Arcminute-scale ephemeris and optical fit uncertainty, in solver pixels.
            double gate=std::clamp(3*s.rms+s.camera.focalPixels*.00032,3.,18.);
            double best=gate,second=1e9;
            size_t ix=obs.size();
            for(size_t i=0;i<obs.size();i++){
                double d=std::hypot(obs[i].x-x,obs[i].y-y);
                if(d<best){second=best;best=d;ix=i;}
                else second=std::min(second,d);
            }
            if(ix==obs.size()||used[ix]||second<best+1.)continue;
            used[ix]=true;
            marks.push_back({"planet",Astronomy_BodyName(body),pixels[ix],std::max(12.,obs[ix].radius+7),best});
        }
    }
    if(!previous.empty()){
        if(previous.size()!=image.color.size())throw std::invalid_argument("Previous frame dimensions differ");
        findTrails(image.color,previous,marks);
        for(int c:{2,1}){
            auto past=lights(previous,c),now=lights(image.color,c);
            for(auto p:now){
                int possible=0;
                bool fixed=false;
                for(auto q:past){
                    auto d=p-q;
                    if(cv::norm(d)<5)fixed=true;
                    double dx=c==2?-d.x:d.x;
                    if(dx>=6&&dx<=image.color.cols*.35&&fabs(d.y)<.6*dx+3)possible++;
                }
                if(fixed||possible!=1)continue;
                bool known=false;
                for(auto& m:marks)if(m.flashes&&cv::norm(p-m.point)<cv::norm(m.end-m.start)*.6
                    &&std::abs((p-m.start).cross(m.end-m.start))<15*cv::norm(m.end-m.start))known=true;
                for(size_t i=0;i<used.size();i++)if(used[i]&&cv::norm(pixels[i]-p)<9)known=true;
                if(known)continue;
                for(size_t i=0;i<used.size();i++)if(cv::norm(pixels[i]-p)<9)used[i]=true;
                marks.push_back({"suspected_plane",c==2?"Plane? red / left":"Plane? green / right",p,12,-1});
            }
        }
    }
    else if(trails)findTrails(image.color,{},marks);
    for(auto& m:marks)if(m.flashes){
        auto d=m.end-m.start;
        for(size_t i=0;i<pixels.size();i++){
            auto q=pixels[i]-m.start;
            if(q.dot(d)>=0&&q.dot(d)<=d.dot(d)&&std::abs(q.cross(d))<15*cv::norm(d))used[i]=true;
        }
    }
    if(unknown)for(size_t i=0;i<used.size();i++)if(!used[i])
        marks.push_back({"unknown","",pixels[i],std::max(5.,obs[i].radius+3),-1});
    return marks;
}
}
