/**
 * @file main.cpp
 * @brief Command-line entry point for image solving, catalog import and tests.
 *
 * Select a search mode, run the solver and write annotated images and machine-
 * readable results. Optional time and location inputs enable navigation estimates.
 */

#include "navigation.h"
#include "deep.h"
#include "objects.h"
#include <iostream>
#include <iomanip>
#include <chrono>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <memory>
#include <set>
using namespace sky;
namespace fs=std::filesystem;
namespace sky {int runRendered(int,unsigned);}

struct Args{
    std::string input,out,index,json,csv,edges,utc,raw,deep;
    bool trails=false,planets=true,unknowns=false;
    std::string previous;
    bool custom=false,preprocess=false,centerOnly=false;
    bool mirror=false,lens=false,synthetic=false,mag=false,unnamed=true,hasLat=false,hasLon=false,vertical=false;
    int rendered=0,tests=0,labels=45,hot=50;
    unsigned seed=12345;
    double lat=0,lon=0,limit=7.5,sigma=5,readNoise=40;
    V up=V::Zero();
    Simulation sim;
};
/**
 * @brief Parse a numeric option and reject trailing text or nonfinite values.
 *
 * @param[in] v (`std::string`) Command-line value.
 *
 * @return (`double`) Validated floating-point value.
 */
static double number(std::string v){
    size_t n;
    double x=std::stod(v,&n);
    if(n!=v.size()||!std::isfinite(x))throw std::invalid_argument("Invalid number");
    return x;
}
/**
 * @brief Validate a nonnegative integer option.
 *
 * @param[in] v (`std::string`) Command-line value.
 *
 * @return (`int`) Integer in the inclusive range zero to one million.
 */
static int count(std::string v){
    double x=number(v);
    if(x<0||x>1000000||floor(x)!=x)throw std::invalid_argument("Invalid count");
    return int(x);
}
/**
 * @brief Validate command-line options and resolve input and output paths.
 *
 * @param[in] argc (`int`) Argument count including the executable.
 * @param[in] argv (`char**`) Argument strings in invocation order.
 *
 * @return (`Args`) Configuration for the selected operation.
 */
static Args parse(int argc,char** argv){
    Args a;
    for(int i=1;i<argc;i++){
        std::string k=argv[i];
        if(k=="--help"){
            std::cout<<R"(StarSolve photo.jpg [--catalog hipparcos.bin] [--output result.png] [--json result.json]
  --preprocess  GoPro HERO13 5568x4872, acquire center then fit full frame
  --center-only  Use the original HERO13 central solve only
  --no-planets  Disable automatic planet candidates (requires --utc or dated JPEG with offset)
  --unknowns    Circle unmatched detections in red
  --trails     Search one exposure for colored trails with repeated flashes
  --planes earlier.jpg  Compare red/left and green/right lights from a fixed camera
  --labels N --magnitudes --named-only --edges hip_pairs.csv --threshold 5 --try-mirror --fit-lens
  --utc YYYY-MM-DDTHH:MM:SSZ [--lat degrees --lon east_degrees] [--up-camera x,y,z]
StarSolve --import stars.csv --catalog hipparcos.bin [--max-mag 7.5]
StarSolve --synthetic [--raw synthetic.png --output synthetic_solved.png]
  --seed N --fov degrees --noise px --dropout fraction --false-stars N --distortion k1
  --read-noise counts --hot-pixels N --dx px --dy px
StarSolve --test N [--seed N]
StarSolve --test-images N [--seed N]
)";
            std::exit(0);
        }
        if(k=="--trails"){a.trails=true;continue;}
        if(k=="--no-planets"){a.planets=false;continue;}
        if(k=="--unknowns"){a.unknowns=true;continue;}
        if(k=="--try-mirror"){a.mirror=true;continue;}
        if(k=="--center-only"){a.preprocess=a.centerOnly=true;continue;}
        if(k=="--preprocess"){a.preprocess=true;continue;}
        if(k=="--fit-lens"){a.lens=true;continue;}
        if(k=="--synthetic"){a.synthetic=true;continue;}
        if(k=="--magnitudes"){a.mag=true;continue;}
        if(k=="--named-only"){a.unnamed=false;continue;}
        if(k.substr(0,2)!="--"&&a.input.empty()){a.input=k;continue;}
        if(++i==argc)throw std::invalid_argument("Missing value for "+k);
        std::string v=argv[i];
        if(k=="--output")a.out=v;
        else if(k=="--json")a.json=v;
        else if(k=="--catalog")a.index=v;
        else if(k=="--import")a.csv=v;
        else if(k=="--raw")a.raw=v;
        else if(k=="--edges")a.edges=v;
        else if(k=="--planes")a.previous=v;
        else if(k=="--utc")a.utc=v;
        else if(k=="--lat"){a.hasLat=true;a.lat=number(v)*degree;}
        else if(k=="--lon"){a.hasLon=true;a.lon=number(v)*degree;}
        else if(k=="--up-camera"){
            std::replace(v.begin(),v.end(),',',' ');
            std::istringstream in(v);char extra;
            if(!(in>>a.up.x()>>a.up.y()>>a.up.z())||in>>extra||!a.up.allFinite()||a.up.norm()<1e-12)
                throw std::invalid_argument("Bad up vector");
            a.vertical=true;
        }
        else if(k=="--seed"){
            double n=number(v);
            if(n<0||n>4294967295.||floor(n)!=n)throw std::invalid_argument("Bad seed");
            a.seed=unsigned(n);
        }
        else if(k=="--test-images")a.rendered=count(v);
        else if(k=="--test")a.tests=count(v);
        else if(k=="--hot-pixels")a.hot=count(v);
        else if(k=="--read-noise")a.readNoise=number(v);
        else if(k=="--threshold")a.sigma=number(v);
        else if(k=="--labels")a.labels=count(v);
        else if(k=="--max-mag")a.limit=number(v);
        else if(k=="--fov")a.sim.fov=number(v)*degree;
        else if(k=="--noise")a.sim.noise=number(v);
        else if(k=="--dropout")a.sim.dropout=number(v);
        else if(k=="--false-stars")a.sim.falseStars=count(v);
        else if(k=="--distortion")a.sim.distortion=number(v);
        else if(k=="--dx")a.sim.dx=number(v);
        else if(k=="--dy")a.sim.dy=number(v);
        else throw std::invalid_argument("Unknown option "+k);
    }
    if((a.preprocess&&a.input.empty())||a.synthetic+!a.input.empty()+!a.csv.empty()+(a.tests>0)+(a.rendered>0)!=1||a.hasLat!=a.hasLon||
       fabs(a.lat)>pi/2||fabs(a.lon)>pi||a.sigma<=0||a.readNoise<0||a.sim.fov<15*degree||
       a.sim.fov>100*degree||a.sim.noise<0||a.sim.dropout<0||a.sim.dropout>1||
       (!a.synthetic&&!a.raw.empty()))throw std::invalid_argument("Invalid options, see --help");
    if(!a.utc.empty())julian(a.utc);
    if(a.tests||a.rendered)return a;
    a.custom=!a.index.empty();
    if(a.index.empty()){
        a.index="hipparcos.bin";
        if(a.csv.empty()&&!fs::exists(a.index))a.index=(fs::absolute(argv[0]).parent_path()/a.index).string();
    }
    a.deep=(fs::path(a.index).parent_path()/"deep.bin").string();
    if(a.synthetic){
        if(a.raw.empty())a.raw="synthetic.png";
        a.input=a.raw;
    }
    if(a.csv.empty()&&a.out.empty()){
        fs::path p(a.input);
        a.out=(p.parent_path()/(p.stem().string()+"_solved.png")).string();
    }
    std::vector<std::string> paths;
    for(auto p:{a.input,a.previous,a.out,a.csv,a.json,a.index,a.deep,a.edges,std::string(argv[0])})if(!p.empty()){
        for(auto& other:paths){
            auto resolve=[](const std::string& path){
                auto f=fs::absolute(path).lexically_normal();
                return fs::canonical(f.parent_path())/f.filename();
            };
            auto x=resolve(p),y=resolve(other);
            bool same=x==y;
#ifdef _WIN32
            same=same||_stricmp(x.string().c_str(),y.string().c_str())==0;
#endif
            if(same||
              (fs::exists(x)&&fs::exists(y)&&fs::equivalent(x,y)))throw std::invalid_argument("Conflicting paths");
        }
        paths.push_back(p);
    }
    for(auto p:{a.raw,a.out})if(!p.empty()&&fs::path(p).extension()!=".png")
        throw std::invalid_argument("Expected .png output");
    return a;
}
/**
 * @brief Prepare a quoted JSON string, omitting control characters.
 *
 * @param[in] v (`const std::string&`) Unquoted input text.
 *
 * @return (`std::string`) Quoted text with escaped quotes and backslashes.
 */
static std::string quote(const std::string& v){
    std::string s="\"";
    for(unsigned char c:v){
        if(c<32)continue;
        if(c=='"'||c=='\\')s+='\\';
        s+=c;
    }
    return s+"\"";
}
/**
 * @brief Format a floating-point value for JSON output.
 *
 * @param[in] x (`double`) Numeric field value.
 *
 * @return (`std::string`) Decimal representation or the JSON literal null for a nonfinite value.
 */
static std::string decimal(double x){
    if(!std::isfinite(x))return "null";
    std::ostringstream o;o<<std::setprecision(13)<<x;return o.str();
}
/**
 * @brief Print solve statistics, annotate the image and write optional JSON results.
 *
 * @param[in] a (`const Args&`) Output paths, display options and navigation inputs.
 * @param[in] cat (`const Catalog&`) Stars indexed by the solution.
 * @param[in] patterns (`size_t`) Total patterns in the indexes used.
 * @param[in] deep (`bool`) True for the narrow-field search.
 * @param[in] image (`const Photo&`) Photo with its source coordinate mapping.
 * @param[in] obs (`const Observations&`) Measured points indexed by the matches.
 * @param[in] s (`Solution`) Solution to report, including failure status.
 * @param[in] elapsed (`double`) Solve pipeline duration in seconds.
 *
 * @par Return value
 * None (void).
 */
static void report(const Args& a,const Catalog& cat,size_t patterns,bool deep,const Photo& image,const Observations& obs,
                   Solution s,double elapsed){

    std::vector<std::string> panel;
    std::ostringstream j;
    std::string frame=a.synthetic?"synthetic J2000 axes":"J2000";
    std::string status=s.solved?"SUCCESS":(s.ambiguous?"AMBIGUOUS":"UNSOLVED");
    int w=image.fullFrame?image.color.cols:image.gray.cols,h=image.fullFrame?image.color.rows:image.gray.rows;
    std::cout<<std::setprecision(11)<<"StarSolve 0.6  "<<a.input<<"  "<<w<<" x "<<h<<"\n"
             <<(deep?"AT-HYG narrow ":"wide ")<<frame<<" explicit UTC "<<(a.utc.empty()?"unavailable":a.utc)<<"\nDetected "<<obs.size()
             <<" matched "<<s.matches.size()<<" patterns "<<patterns<<" quads "<<s.quads
             <<" candidates "<<s.candidates<<" solve pipeline seconds "<<elapsed<<"\n"<<status<<"\n";
    j<<std::setprecision(14)<<"{\"status\":"<<quote(status)<<",\"input\":"<<quote(a.input)
     <<",\"search\":"<<quote(deep?"narrow":"wide")<<",\"frame\":"<<quote(frame)<<",\"time\":"<<(a.utc.empty()?"null":quote(a.utc))
     <<",\"width\":"<<w<<",\"height\":"<<h<<",\"detected\":"<<obs.size()
     <<",\"quads\":"<<s.quads<<",\"candidates\":"<<s.candidates<<",\"seconds\":"<<elapsed;
    if(a.preprocess){
        j<<",\"preprocess\":\"hero13_8x7\",\"source_width\":"<<image.color.cols
         <<",\"source_height\":"<<image.color.rows<<",\"projection\":"<<quote(image.fullFrame?"full frame":"rectified center")
         <<",\"full_frame\":"<<(image.fullFrame?"true":"false");
        std::cout<<"GoPro HERO13: "<<(image.fullFrame?"full frame":"rectified center")<<"; PNG uses original pixels\n";
    }
    if(s.solved){
        auto c=s.camera;Q q=c.orientation;M r=q.toRotationMatrix();
        auto pos=pointing(q);
        double na=std::numeric_limits<double>::quiet_NaN();
        double ra=pos.raRollValid?pos.ra/degree:na,dec=pos.dec/degree,roll=pos.raRollValid?pos.roll/degree:na;
        auto span=[&](bool horizontal){
            ObservedStar l{c.cx,c.cy,0},r=l;
            if(horizontal){l.x=-.5;r.x=w-.5;}else{l.y=-.5;r.y=h-.5;}
            return angle(c.ray(l),c.ray(r))/degree;
        };
        double fx=span(true),fy=span(false);
        std::cout<<"RA deg "<<decimal(ra)<<" Dec deg "<<dec<<" roll deg "<<decimal(roll)
                 <<"\nFocal px "<<c.focalPixels<<" FOV deg "<<fx<<" x "<<fy
                 <<"\nIndependent "<<s.independent<<" log chance score "<<s.logChance<<" RMS px "<<s.rms
                 <<"\nCenter px "<<c.cx<<" "<<c.cy<<" k1 "<<c.k1<<"\nParity "<<c.parity<<" quaternion w x y z "<<q.w()<<" "<<q.vec().transpose()<<"\nR\n"<<r<<"\n";
        panel={cv::format("RA %.4f   Dec %+.4f   Roll %+.2f deg",ra,dec,roll),
               cv::format("FOV %.3f x %.3f deg   f %.1f px",fx,fy,c.focalPixels),
               cv::format("%d / %d matches   RMS %.3f px",int(s.matches.size()),int(obs.size()),s.rms)};
        j<<",\"ra_deg\":"<<decimal(ra)<<",\"dec_deg\":"<<dec<<",\"roll_deg\":"<<decimal(roll)
         <<",\"focal_px\":"<<c.focalPixels<<",\"fov_deg\":["<<fx<<","<<fy<<"],\"rms_px\":"<<s.rms
         <<",\"independent\":"<<s.independent<<",\"log_chance_score\":"<<s.logChance
         <<",\"center_px\":["<<c.cx<<","<<c.cy<<"],\"k1\":"<<c.k1<<",\"parity\":"<<c.parity<<",\"q_wxyz\":["<<q.w()<<","<<q.x()<<","<<q.y()<<","<<q.z()<<"],\"R\":[";
        for(int i=0;i<3;i++)j<<(i?",[":"[")<<r(i,0)<<","<<r(i,1)<<","<<r(i,2)<<"]";
        j<<"]";
        double lat=na,lon=na,az=na,el=na,hr=na;
        if(a.hasLat){lat=a.lat;lon=a.lon;}
        if(!a.utc.empty()){
            double jd=julian(a.utc);
            Q date=precess(jd)*q;
            if(a.vertical){
                Site site=inferSite(date,a.up,jd);
                if(!a.hasLat){lat=site.latitude;if(site.longitudeValid)lon=site.longitude;}
                j<<",\"vertical_lat_deg\":"<<site.latitude/degree<<",\"vertical_lon_deg\":"
                 <<decimal(site.longitudeValid?site.longitude/degree:na);
            }
            if(std::isfinite(lon)){
                auto p=horizontal(date,jd,lat,lon);
                el=p.elevation;
                if(p.azRollValid){az=p.azimuth;hr=p.roll;}
                s.localValid=true;
            }
        }
        s.locationValid=std::isfinite(lon);
        auto deg=[&](double x){return decimal(x/degree);};
        std::cout<<"Latitude / longitude deg "<<deg(lat)<<" / "<<deg(lon)
                 <<"\nAzimuth / elevation / horizon roll deg "<<deg(az)<<" / "<<deg(el)<<" / "<<deg(hr)
                 <<"\nnull = unavailable or singular\nName ID mag X Y residual_px\n";
        j<<",\"latitude_deg\":"<<deg(lat)<<",\"longitude_deg\":"<<deg(lon)<<",\"azimuth_deg\":"<<deg(az)
         <<",\"elevation_deg\":"<<deg(el)<<",\"horizon_roll_deg\":"<<deg(hr)
         <<",\"site_source\":"<<(a.hasLat?"\"provided\"":s.locationValid?"\"vertical\"":"null");
        if(s.localValid)panel.push_back(cv::format("Az %.3f   El %+.3f   HR %+.2f deg",az/degree,el/degree,hr/degree));
    }
    if(a.preprocess)panel.insert(panel.begin(),image.fullFrame?"HERO13 / full frame 5568 x 4872":"HERO13 / rectified center 1200 x 1200");
    j<<",\"matches\":[";
    bool first=true;
    for(auto m:s.matches){
        auto& star=cat[m.catalogIndex];auto& o=obs[m.observedIndex];
        std::cout<<(star.name.empty()?"HIP":star.name)<<" "<<star.id<<" "<<star.magnitude<<" "<<o.x<<" "<<o.y<<" "<<m.residual<<"\n";
        j<<(first?"":",")<<"{\"id\":"<<star.id<<",\"name\":"<<quote(star.name)<<",\"mag\":"<<star.magnitude
         <<",\"x\":"<<o.x<<",\"y\":"<<o.y<<",\"residual_px\":"<<m.residual;
        if(a.preprocess){
            auto p=image.sourcePoint(o.x,o.y);
            j<<",\"source_x\":"<<p.x<<",\"source_y\":"<<p.y;
        }
        j<<"}";
        first=false;
    }
    double jd=!a.planets?0:!a.utc.empty()?julian(a.utc):photoTime(a.input);
    if(a.planets&&jd&&a.utc.empty())std::cout<<"Planet time from JPEG EXIF (mid-exposure)\n";
    auto markers=identify(image,s,obs,jd,a.unknowns,a.previous,a.trails);
    if(a.planets&&s.solved&&!jd)std::cout<<"Planets skipped: supply --utc or JPEG time with UTC offset\n";
    j<<"],\"planet_time_source\":"<<quote(!a.planets?"disabled":!jd?"unavailable":a.utc.empty()?"EXIF":"explicit")
     <<",\"planet_jd\":"<<(jd?decimal(jd):"null")<<",\"objects\":[";
    first=true;
    for(auto& m:markers){
        if(!m.name.empty())std::cout<<m.name<<" candidate "<<m.point.x<<" "<<m.point.y<<"\n";
        j<<(first?"":",")<<"{\"kind\":"<<quote(m.kind)<<",\"name\":"<<quote(m.name)
         <<",\"source_x\":"<<m.point.x<<",\"source_y\":"<<m.point.y;
        if(m.flashes)j<<",\"flash_count\":"<<m.flashes<<",\"trail_segment_px\":["
            <<m.start.x<<","<<m.start.y<<","<<m.end.x<<","<<m.end.y<<"]";
        if(m.error>=0)j<<",\"projection_error_px\":"<<m.error;
        j<<"}";
        first=false;
    }
    j<<"]}\n";
    image.annotate(a.out,s,cat,obs,a.labels,a.mag,a.unnamed,a.edges,panel,markers);
    if(!a.json.empty()){
        std::ofstream out(a.json);
        if(!(out<<j.str()<<std::flush))throw std::runtime_error("Cannot write JSON");
    }
    std::cout<<"Output "<<a.out<<"\n";
}
/**
 * @brief Dispatch a catalog import, test run or plate solve.
 *
 * @param[in] argc (`int`) Argument count including the executable.
 * @param[in] argv (`char**`) Command-line argument strings.
 *
 * @return (`int`) Zero on success, one on solve or test failure, two on a logic or argument error and three on other caught exceptions.
 */
int main(int argc,char** argv)try{
    auto a=parse(argc,argv);
    if(a.rendered)return runRendered(a.rendered,a.seed);
    if(a.tests)return runTests(a.tests,a.seed);
    auto start=std::chrono::steady_clock::now();
    std::unique_ptr<Solver> solver;
    if(!a.csv.empty()){
        std::ifstream in(a.csv);
        if(!in)throw std::runtime_error("Cannot open catalog CSV");
        Solver db(importCSV(in,a.limit),true);
        std::ofstream out(a.index,std::ios::binary);
        db.save(out);out.close();
        if(!out)throw std::runtime_error("Cannot save index");
        std::cout<<db.catalog().size()<<" stars, "<<db.patternCount()<<" patterns\n";
        return 0;
    }
    if(a.synthetic){
        solver=std::make_unique<Solver>(generateCatalog(a.seed));
        auto f=simulate(solver->catalog(),a.seed^0x9e3779b9u,a.sim);
        render(f,a.seed,a.raw,a.readNoise,a.hot);
    }else{
        std::ifstream in(a.index,std::ios::binary);
        if(!in)throw std::runtime_error("Cannot open "+a.index+" (see --import)");
        solver=std::make_unique<Solver>(in);
    }
    Photo photo(a.input,a.preprocess);
    auto obs=photo.detect(a.sigma);
    Options opt;
    if(!a.synthetic){opt.minFov=8*degree;opt.maxBright=14;opt.gate=3;}
    opt.fitLens=a.lens;
    int width=photo.gray.cols,height=photo.gray.rows;
    auto s=solver->solve(obs,width,height,opt);
    if(a.mirror){
        auto flipped=obs;
        for(auto& p:flipped)p.x=width-1-p.x;
        auto other=solver->solve(flipped,width,height,opt);
        int candidates=s.candidates+other.candidates,quads=s.quads+other.quads;
        if((other.solved&&s.solved)||other.ambiguous||s.ambiguous){
            s=Solution{};s.ambiguous=true;
        }else if(other.solved){
            s=other;s.parity=s.camera.parity=-1;
            s.camera.cx=width-1-s.camera.cx;
        }
        s.candidates=candidates;s.quads=quads;
    }
    if(a.preprocess&&!a.centerOnly)photo.expand(s,solver->catalog(),obs,a.sigma);
    DeepResult narrow;
    if(!s.solved&&!s.ambiguous&&!a.synthetic&&!a.custom&&!a.preprocess){
        if(!fs::exists(a.deep))std::cerr<<"Missing deep.bin, only wide search available\n";
        else{
            auto peaks=detectPeaks(photo.gray);
            narrow=solveDeep(a.deep,peaks,width,height,a.mirror);
            narrow.solution.candidates+=s.candidates;
            narrow.solution.quads+=s.quads;
            s=narrow.solution;
            obs=std::move(peaks);
        }
    }
    report(a,narrow.patterns?narrow.stars:solver->catalog(),solver->patternCount()+narrow.patterns,
           narrow.patterns!=0,photo,obs,s,std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count());
    return s.solved?0:1;
}catch(const std::logic_error& e){std::cerr<<e.what()<<"\n";return 2;}
catch(const std::exception& e){std::cerr<<e.what()<<"\n";return 3;}





