/**
 * @file imaging.cpp
 * @brief Image preparation, star centroid measurements and labeled output.
 *
 * Wide fields use connected components. Dense fields use local peaks. The HERO13
 * profile maps detections back to the original photo for annotation.
 */

#include "objects.h"
#include "astronomy.h"
#include <opencv2/imgproc.hpp>
#ifndef __EMSCRIPTEN__
#include <opencv2/imgcodecs.hpp>
#endif
#include <fstream>
#include <map>
#include <sstream>
namespace sky {
/**
 * @brief Measure local maxima above a smooth background in a dense star field.
 *
 * @param[in] gray (`const cv::Mat&`) Single-channel floating-point image.
 *
 * @return (`Observations`) Up to 1200 intensity-weighted centroids in decreasing brightness order.
 */
Observations detectPeaks(const cv::Mat& gray){
    cv::Mat background,a,maximum;
    cv::GaussianBlur(gray,background,{0,0},12);
    a=gray-background;
    cv::dilate(a,maximum,cv::Mat::ones(9,9,CV_8U));
    Observations peaks;
    for(int y=12;y<gray.rows-12;y++)for(int x=12;x<gray.cols-12;x++){
        double peak=a.at<float>(y,x);
        if(peak<=12||peak!=maximum.at<float>(y,x))continue;
        double sum=0,dx=0,dy=0;
        for(int i=-5;i<=5;i++)for(int j=-5;j<=5;j++){
            double w=std::max(0.,a.at<float>(y+i,x+j)-std::max(6.,peak*.08));
            dx+=w*j;dy+=w*i;sum+=w;
        }
        if(sum<120||dx*dx+dy*dy>5*sum*sum)continue;
        peaks.push_back({x+dx/sum,y+dy/sum,sum,3});
    }
    std::sort(peaks.begin(),peaks.end(),[](const auto& a,const auto& b){return a.brightness>b.brightness;});
    if(peaks.size()>1200)peaks.resize(1200);
    return peaks;
}
#ifndef __EMSCRIPTEN__
/**
 * @brief Write the image to disk and report encoding failures.
 *
 * @param[in] p (`const std::string&`) Destination PNG path.
 * @param[in] img (`const cv::Mat&`) Raster to encode.
 *
 * @par Return value
 * None (void).
 */
static void writePNG(const std::string& p,const cv::Mat& img){
    if(!cv::imwrite(p,img))throw std::runtime_error("Cannot write PNG");
}
/**
 * @brief Render synthetic observations into a noisy 16-bit test image.
 *
 * @param[in] frame (`const Frame&`) Simulated camera and image points.
 * @param[in] seed (`unsigned`) Random seed for noise and pixel defects.
 * @param[in] path (`const std::string&`) Destination PNG path.
 * @param[in] noise (`double`) Background standard deviation in sensor counts.
 * @param[in] hot (`int`) Number of random saturated pixel placements.
 *
 * @par Return value
 * None (void).
 */
void render(const Frame& frame,unsigned seed,const std::string& path,double noise,int hot){
    cv::RNG rng(seed+1ull);
    cv::Mat img(frame.truth.height,frame.truth.width,CV_32F);
    rng.fill(img,cv::RNG::NORMAL,1200.,noise);
    for(auto& p:frame.points){
        double amp=p.brightness*165000;
        for(int y=std::max(0,int(p.y)-6);y<=std::min(img.rows-1,int(p.y)+6);y++)
        for(int x=std::max(0,int(p.x)-6);x<=std::min(img.cols-1,int(p.x)+6);x++){
            double i=x-p.x,j=y-p.y;
            img.at<float>(y,x)+=float(amp*exp(-(i*i+j*j)/3.125));
        }
    }
    for(int i=0;i<hot;i++)img.at<float>(rng.uniform(0,img.rows),rng.uniform(0,img.cols))=65535;
    img.convertTo(img,CV_16U);
    writePNG(path,img);
}
#endif
/**
 * @brief Select a sample quantile by partitioning the input in place.
 *
 * @param[in,out] a (`std::vector<float>&`) Nonempty sample buffer reordered during selection.
 * @param[in] p (`double`) Fractional rank from zero to one.
 *
 * @return (`double`) Value at the rounded-down rank.
 */
static double percentile(std::vector<float>& a,double p){
    auto i=a.begin()+size_t((a.size()-1)*p);
    std::nth_element(a.begin(),i,a.end());
    return *i;
}
// Empirical HERO13 Black 8:7 photo profile. Use the same mapping for
// inverse image sampling and for projecting measured stars onto the JPEG.
/**
 * @brief Map a detection pixel to the source photo using the active lens profile.
 *
 * @param[in] u (`double`) Detection view column in pixels.
 * @param[in] v (`double`) Detection view row in pixels.
 *
 * @return (`cv::Point2f`) Source pixel coordinates, unchanged for ordinary photos.
 */
cv::Point2f Photo::sourcePoint(double u,double v)const{
    if(!goPro||fullFrame)return {float(u),float(v)};
    float x=(float(u)-599.5f)*(2200.f/1200.f);
    float y=(float(v)-599.5f)*(2200.f/1200.f);
    float dx=x/2276.f,dy=y/2276.f;
    float a=1.f+.242f*(dx*dx+dy*dy);
    x=x*a+1.8f;
    y=y*a+2.25f;
    float r=std::hypot(x,y)/2900.f;
    float scale=r>0?std::atan(r)/r:1.f;
    return {2783.5f+x*scale,2435.5f+y*scale};
}

/**
 * @brief Load the annotation raster and construct the grayscale detection view.
 *
 * @param[in] path (`const std::string&`) Input image path.
 * @param[in] preprocess (`bool`) Rectify the central field of a 5568 by 4872 HERO13 image for detection.
 */
#ifndef __EMSCRIPTEN__
Photo::Photo(const std::string& path,bool preprocess)
    :Photo(cv::imread(path,cv::IMREAD_UNCHANGED),preprocess){}
#endif
Photo::Photo(cv::Mat raw,bool preprocess):goPro(preprocess){
    if(raw.empty())throw std::runtime_error("Unreadable image");
    if(raw.channels()==4)cv::cvtColor(raw,raw,cv::COLOR_BGRA2BGR);
    if(raw.channels()==1)cv::cvtColor(raw,raw,cv::COLOR_GRAY2BGR);
    if(goPro){
        if(raw.size()!=cv::Size(5568,4872)||raw.type()!=CV_8UC3)
            throw std::invalid_argument("--preprocess requires a 5568 x 4872 8-bit GoPro HERO13 photo");
        color=raw;
        cv::Mat map(1200,1200,CV_32FC2),view;
        for(int y=0;y<map.rows;y++){
            auto row=map.ptr<cv::Point2f>(y);
            for(int x=0;x<map.cols;x++)row[x]=sourcePoint(x,y);
        }
        cv::remap(color,view,map,cv::noArray(),cv::INTER_LINEAR);
        cv::cvtColor(view,gray,cv::COLOR_BGR2GRAY);
        gray.convertTo(gray,CV_32F);
        return;
    }
    cv::cvtColor(raw,gray,cv::COLOR_BGR2GRAY);
    gray.convertTo(gray,CV_32F);
    if(raw.depth()==CV_8U)color=raw;
    else{
        std::vector<float> values(gray.begin<float>(),gray.end<float>());
        double black=percentile(values,.02),white=percentile(values,.99999);
        double scale=230/std::max(1.,white-black);
        raw.convertTo(color,CV_8U,scale,3-black*scale);
    }
}
/**
 * @brief Measure compact connected sources above the estimated sky background.
 *
 * @param[in] threshold (`double`) Detection threshold in robust noise standard deviations.
 *
 * @return (`Observations`) Up to 1000 centroids sorted by decreasing integrated brightness.
 */
Observations Photo::detect(double threshold)const{
    cv::Mat bg,res,mask,labels,stats,centers;
    cv::GaussianBlur(gray,bg,{0,0},15);
    res=gray-bg;
    std::vector<float> samples;
    for(int y=0;y<res.rows;y+=3)for(int x=0;x<res.cols;x+=3)samples.push_back(res.at<float>(y,x));
    double median=percentile(samples,.5);
    for(float& v:samples)v=float(fabs(v-median));
    double sigma=std::max(.5,1.4826*percentile(samples,.5));
    mask=res>median+threshold*sigma;
    int count=cv::connectedComponentsWithStats(mask,labels,stats,centers);
    Observations out;
    for(int k=1;k<count;k++){
        int* s=stats.ptr<int>(k);
        int x0=s[0],y0=s[1],w=s[2],h=s[3];
        if(s[4]<3||s[4]>1200||w>3*h||h>3*w||x0==0||y0==0||x0+w==gray.cols||y0+h==gray.rows)continue;
        double sum=0,xs=0,ys=0,xx=0,yy=0,xy=0;
        for(int y=y0;y<y0+h;y++)for(int x=x0;x<x0+w;x++)if(labels.at<int>(y,x)==k){
            double v=std::max(0.,res.at<float>(y,x)-median);
            sum+=v;xs+=x*v;ys+=y*v;xx+=x*x*v;yy+=y*y*v;xy+=x*y*v;
        }
        if(sum<=0)continue;
        xs/=sum;ys/=sum;xx=xx/sum-xs*xs;yy=yy/sum-ys*ys;xy=xy/sum-xs*ys;
        if(hypot(xx-yy,2*xy)>.87*(xx+yy))continue;
        out.push_back({xs,ys,sum,sqrt(s[4]/pi)});
    }
    std::sort(out.begin(),out.end(),[](auto& a,auto& b){return a.brightness>b.brightness;});
    if(out.size()>1000)out.resize(1000);
    return out;
}
/**
 * @brief Detect stars over the complete HERO13 photo and refine the lens and pose.
 *
 * @param[in,out] seed (Solution&) Central solution replaced only on success.
 * @param[in] cat (const Catalog&) Wide-field reference stars.
 * @param[in,out] obs (Observations&) Central detections replaced by source pixels on success.
 * @param[in] threshold (double) Detection threshold in noise standard deviations.
 * @return (bool) True when the full-frame solution is verified.
 */
bool Photo::expand(Solution& seed,const Catalog& cat,Observations& obs,double threshold){
    if(!goPro||fullFrame||!seed.solved||seed.ambiguous)return false;
    Photo view=*this;
    cv::Mat small;
    cv::resize(color,small,cv::Size(),.5,.5,cv::INTER_AREA);
    view.gray.release();
    cv::cvtColor(small,view.gray,cv::COLOR_BGR2GRAY);
    view.gray.convertTo(view.gray,CV_32F);
    auto points=view.detect(threshold);
    for(auto& p:points){p.x=2*p.x+.5;p.y=2*p.y+.5;p.radius*=2;}
    // Approximate native profile from the 8:7 sequence. Each fit estimates
    // the actual center, focal length and radial coefficient from the stars.
    Camera lens(color.cols,color.rows);
    lens.cx+=1.8;lens.cy+=2.25;lens.focalPixels=2283;lens.k1=.005;
    if(!extendField(seed,cat,points,lens))return false;
    obs=std::move(points);
    fullFrame=true;
    return true;
}
/**
 * @brief Save a labeled copy of the photo in source pixel coordinates.
 *
 * @param[in] path (`const std::string&`) Destination PNG path.
 * @param[in] s (`const Solution&`) Solve status, orientation and star matches.
 * @param[in] cat (`const Catalog&`) Catalog addressed by the matches.
 * @param[in] obs (`const Observations&`) Centroids addressed by the matches.
 * @param[in] limit (`int`) Maximum number of star labels.
 * @param[in] mag (`bool`) Append apparent magnitudes to labels.
 * @param[in] unnamed (`bool`) Allow identifiers when proper names are unavailable.
 * @param[in] lines (`const std::string&`) Optional file of star identifier pairs to connect.
 * @param[in] markers (const std::vector<Marker>&) Planet, aircraft and unmatched source annotations in original pixels.
 * @param[in] panel (`std::vector<std::string>`) Status lines to draw beneath the verification heading.
 *
 * @par Return value
 * None (void).
 */
#ifndef __EMSCRIPTEN__
void Photo::annotate(const std::string& path,const Solution& s,const Catalog& cat,const Observations& obs,
                     int limit,bool mag,bool unnamed,const std::string& lines,std::vector<std::string> panel,const std::vector<Marker>& markers)const{
    cv::Mat img=color.clone();
    const int W=img.cols,H=img.rows;
    double scale=std::clamp(W/2700.,.42,1.2);
    int step=int(36*scale)+5;
    cv::Scalar green(100,245,125),white(245,245,240),blue(255,210,80);
    auto text=[&](const std::string& t,cv::Point p,cv::Scalar ink){
        cv::putText(img,t,p,0,scale,cv::Scalar::all(0),3,cv::LINE_AA);
        cv::putText(img,t,p,0,scale,ink,1,cv::LINE_AA);
    };
    cv::Rect box(0,0,std::min(W,int(scale*620)),std::min(H,step*int(panel.size()+1)+10));
    std::vector<cv::Rect> used{box};
    if(s.solved){
        std::map<uint32_t,cv::Point> points;
        auto sorted=s.matches;
        std::sort(sorted.begin(),sorted.end(),[&](auto a,auto b){
            return cat[a.catalogIndex].magnitude<cat[b.catalogIndex].magnitude;
        });
        for(auto m:sorted){
            auto& o=obs[m.observedIndex];
            points[cat[m.catalogIndex].id]=goPro?cv::Point(sourcePoint(o.x,o.y)):cv::Point(cvRound(o.x),cvRound(o.y));
        }
        if(!lines.empty()){
            std::ifstream in(lines);
            if(!in)throw std::runtime_error("Cannot open edges");
            std::string row;
            while(std::getline(in,row)){
                std::replace(row.begin(),row.end(),',',' ');
                std::istringstream r(row);uint32_t a,b;
                if(!(r>>a>>b))throw std::runtime_error("Expected two IDs per edge");
                if(points.count(a)&&points.count(b))cv::line(img,points[a],points[b],{130,90,50},1,cv::LINE_AA);
            }
        }
        for(auto m:sorted){
            auto& a=cat[m.catalogIndex];auto p=points.at(a.id);
            int radius=cvRound(obs[m.observedIndex].radius+6*scale);
            cv::circle(img,p,radius,green,1,cv::LINE_AA);
            if(limit<=0||(a.name.empty()&&!unnamed))continue;
            std::string name=a.name.empty()?"HIP "+std::to_string(a.id):a.name;
            if(mag)name+=" "+cv::format("%.1f",a.magnitude);
            int base;
            auto size=cv::getTextSize(name,0,scale,1,&base);
            for(int x:{p.x+radius+4,p.x-radius-4-size.width}){
                cv::Rect bounds(x,p.y-size.height-3,size.width+4,size.height+base+6);
                if(x<0||bounds.y<0||bounds.br().x>=W||bounds.br().y>=H)continue;
                if(std::any_of(used.begin(),used.end(),[&](auto u){return (u&bounds).area()>0;}))continue;
                used.push_back(bounds);text(name,{x,p.y},white);limit--;break;
            }
        }
        cv::Point center=goPro?cv::Point(sourcePoint(s.camera.cx,s.camera.cy)):cv::Point(W/2,H/2);
        cv::drawMarker(img,center,blue,cv::MARKER_CROSS,18);
        auto pos=pointing(s.camera.orientation);
        if(pos.raRollValid)for(int k=0;k<2;k++){
            double t=-pos.roll+k*pi/2;
            cv::Point d(cvRound(-s.parity*sin(t)*64*scale),cvRound(-cos(t)*64*scale));
            cv::arrowedLine(img,center,center+d,blue,1,cv::LINE_AA);
            text(k?"E":"N",center+d+cv::Point(4,0),blue);
        }
    }
    for(auto& m:markers){
        cv::Scalar ink=m.kind=="planet"?cv::Scalar(255,85,30):
                       m.kind=="suspected_plane"?cv::Scalar(30,30,255):cv::Scalar::all(175);
        if(m.flashes){
            cv::circle(img,m.start,12,ink,2,cv::LINE_AA);
            cv::circle(img,m.end,12,ink,2,cv::LINE_AA);
        }
        int r=cvRound(m.radius);
        cv::circle(img,m.point,r,ink,m.kind=="unknown"?1:2,cv::LINE_AA);
        if(!m.name.empty()){
            int width=cv::getTextSize(m.name,0,scale,1,nullptr).width;
            int x=cvRound(m.point.x)+r+4;
            if(x+width>=W)x=std::max(0,cvRound(m.point.x)-width-r-4);
            text(m.name,{x,std::clamp(cvRound(m.point.y),step,H-1)},ink);
        }
    }
    img(box).convertTo(img(box),-1,.28,8);
    text(s.solved?"STARSOLVE  /  VERIFIED":"STARSOLVE  /  UNSOLVED",{10,step},s.solved?green:cv::Scalar(80,90,255));
    int y=step;
    for(auto& line:panel)text(line,{10,y+=step},white);
    writePNG(path,img);
}
#endif
}
