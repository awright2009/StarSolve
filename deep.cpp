/**
 * @file deep.cpp
 * @brief Narrow-field recognition using the SSDEEP01 star index.
 *
 * Compare normalized distances between four stars, estimate the camera pose and
 * verify it against nearby catalog stars.
 */

#include "deep.h"
#include <fstream>
#include <stdexcept>
#include <numeric>
namespace sky {
using Four=std::array<int,4>;
using Rays=std::array<V,4>;
Q attitude(const Rays&,const Rays&);
bool verifyDeep(Solution&,const Catalog&,const Observations&,const Four&,const Four&);
namespace {
struct Entry {
    float x,y,z,mag;
    uint32_t id;
    char name[20];
    /**
     * @brief Recover a unit direction from the stored star coordinates.
     *
     * @return (`V`) Normalized celestial direction.
     */
    V dir()const{return V(x,y,z).normalized();}
};
struct Quad {uint32_t index[4];uint16_t ratio[5],span;};
static_assert(sizeof(Entry)==40&&sizeof(Quad)==28,"Index ABI");
struct Index {
    std::vector<Entry> cat;
    std::vector<uint32_t> offsets;
    std::vector<Quad> quads;
    /**
     * @brief Read the deep catalog, bin offsets and quads and validate their sizes.
     *
     * @param[in] path (`const std::string&`) Path to the SSDEEP01 binary file.
     */
    explicit Index(const std::string& path){
        std::ifstream in(path,std::ios::binary);
        char magic[8];uint32_t n,m;
        if(!in.read(magic,8)||std::string(magic,8)!="SSDEEP01"||
           !in.read((char*)&n,4)||!in.read((char*)&m,4)||!n||n>4000000||!m||m>20000000)
            throw std::runtime_error("Invalid deep catalog header");
        cat.resize(n);offsets.resize((1<<20)+1);quads.resize(m);
        if(!in.read((char*)cat.data(),n*sizeof(Entry))||
           !in.read((char*)offsets.data(),offsets.size()*4)||
           !in.read((char*)quads.data(),m*sizeof(Quad))||
           offsets.back()!=m||!std::is_sorted(offsets.begin(),offsets.end()))
            throw std::runtime_error("Bad deep index");
    }
    // Limit verification to a cone about the proposed optical axis.
    /**
     * @brief Select up to 2600 bright stars around a candidate optical axis.
     *
     * @param[in] camera (`const Camera&`) Proposed pose and image geometry.
     * @param[in] q (`const Quad&`) Candidate catalog quad.
     * @param[out] target (`Four&`) Quad indices in the local catalog, or -1 for missing stars.
     *
     * @return (`Catalog`) Local catalog for verifying the proposed field.
     */
    Catalog cone(const Camera& camera,const Quad& q,Four& target)const{
        V z=camera.orientation*V::UnitZ();
        double radius=.53*hypot(camera.width,camera.height)/camera.focalPixels;
        double limit=cos(radius);
        auto it=std::lower_bound(cat.begin(),cat.end(),z.z()-radius,[](const Entry&e,double x){return e.z<x;});
        std::vector<int> nearby;
        for(;it!=cat.end()&&it->z<z.z()+radius;++it)
            if(it->x*z.x()+it->y*z.y()+it->z*z.z()>limit)nearby.push_back(int(it-cat.begin()));
        if(nearby.size()>2600){
            std::nth_element(nearby.begin(),nearby.begin()+2600,nearby.end(),
                [&](int a,int b){return cat[a].mag<cat[b].mag;});
            nearby.resize(2600);
        }
        Catalog c;
        target.fill(-1);
        for(int j:nearby){
            auto& a=cat[j];
            for(int k=0;k<4;k++)if(q.index[k]==uint32_t(j))target[k]=int(c.size());
            c.push_back({a.id,std::string(a.name,std::find(a.name,a.name+20,'\0')),a.dir(),a.mag});
        }
        return c;
    }
};
/**
 * @brief Order quad vertices by the sum of incident edge lengths.
 *
 * @tparam P Container of four vectors.
 * @param[in] points (`const P&`) Four image points or direction vectors.
 *
 * @return (`Four`) Vertex indices from smallest to largest sum.
 */
template<class P> Four bySum(const P& points){
    double sum[4]={};
    for(int i=0;i<4;i++)for(int j=0;j<i;j++){
        double d=(points[i]-points[j]).norm();sum[i]+=d;sum[j]+=d;
    }
    Four order{0,1,2,3};
    std::sort(order.begin(),order.end(),[&](int i,int j){return sum[i]<sum[j];});
    return order;
}
/**
 * @brief Search the quad bins for a field supported by independent observations.
 *
 * @param[in] db (`const Index&`) Loaded deep index.
 * @param[in] obs (`const Observations&`) Detections ordered brightest first.
 * @param[in] width (`int`) Image width in pixels.
 * @param[in] height (`int`) Image height in pixels.
 *
 * @return (`DeepResult`) Candidate solution, local catalog and pattern count including failure or ambiguity status.
 */
DeepResult search(const Index& db,const Observations& obs,int width,int height){
    DeepResult out;out.patterns=db.quads.size();
    auto& best=out.solution;
    std::vector<int> bright;
    for(int i=0;i<int(obs.size())&&bright.size()<24;i++){
        bool separated=true;
        for(int j:bright)if(hypot(obs[i].x-obs[j].x,obs[i].y-obs[j].y)<.008*std::max(width,height))separated=false;
        if(separated)bright.push_back(i);
    }
    auto visit=[&](Four seed,double tolerance){
        std::array<Eigen::Vector2d,4> p;
        double edges[6];int n=0;
        for(int i=0;i<4;i++){
            seed[i]=bright[seed[i]];
            p[i]={obs[seed[i]].x,obs[seed[i]].y};
            for(int j=0;j<i;j++)edges[n++]=(p[i]-p[j]).norm();
        }
        std::sort(edges,edges+6);
        double span=edges[5];
        if(span<.16*std::max(width,height)||edges[0]<.018*std::max(width,height))return;
        best.quads++;
        Four order=bySum(p);
        int r[5],lo[5],hi[5],tol=int(ceil(tolerance*65535))+1;
        for(int i=0;i<5;i++){
            r[i]=int(round(65535*edges[i]/span));
            lo[i]=std::max(0,r[i]-tol)>>11;hi[i]=std::min(65535,r[i]+tol)>>11;
        }
        auto check=[&](const Quad& q){
            for(int k=0;k<5;k++)if(abs(int(q.ratio[k])-r[k])>tol)return;
            if(!q.span)return;
            double f=span*300000/q.span;
            if(f<5*width||f>120*width)return;
            Rays cat,rays,target;
            for(int i=0;i<4;i++)cat[i]=db.cat.at(q.index[i]).dir();
            Four other=bySum(cat);
            Camera cam(width,height);
            // Use the actual spherical span to correct the quantized scale.
            for(int iter=0;iter<3;iter++){
                cam.focalPixels=f;
                double a=0,b=0;
                for(int i=0;i<4;i++){
                    rays[i]=cam.ray(obs[seed[order[i]]]);target[i]=cat[other[i]];
                    for(int j=0;j<i;j++){
                        a=std::max(a,(rays[i]-rays[j]).norm());
                        b=std::max(b,(target[i]-target[j]).norm());
                    }
                }
                if(b<1e-6)return;
                if(iter<2)f*=a/b;
            }
            cam.orientation=attitude(rays,target);
            for(int i=0;i<4;i++)if((cam.orientation*rays[i]-target[i]).norm()*f>5)return;
            best.candidates++;
            Four ref;
            Catalog local=db.cone(cam,q,ref);
            if(*std::min_element(ref.begin(),ref.end())<0)return;
            Solution s;s.camera=cam;
            if(!verifyDeep(s,local,obs,seed,ref))return;
            if(best.solved&&best.camera.orientation.angularDistance(s.camera.orientation)>.001&&
               std::min(best.matches.size(),s.matches.size())>=.9*std::max(best.matches.size(),s.matches.size())){
                best.ambiguous=true;return;
            }
            if(!best.ambiguous&&s.matches.size()>best.matches.size()){
                s.solved=true;s.candidates=best.candidates;s.quads=best.quads;
                best=std::move(s);out.stars=std::move(local);
            }
        };
        for(int i=lo[0];i<=hi[0];i++)for(int j=lo[1];j<=hi[1];j++)
        for(int k=lo[2];k<=hi[2];k++)for(int l=lo[4];l<=hi[4];l++){
            int key=((i*32+j)*32+k)*32+l;
            for(auto v=db.offsets[key];v<db.offsets[key+1];v++)check(db.quads[v]);
        }
    };
    struct Pass {int first,last;double tol;};
    for(Pass pass:std::array<Pass,4>{{{0,10,.0028},{10,16,.0025},{0,12,.006},{16,24,.0022}}}){
        int top=std::min(int(bright.size()),pass.last);
        for(int a=0;a<top;a++)for(int b=a+1;b<top;b++)for(int c=b+1;c<top;c++)
        for(int d=std::max(c+1,pass.first);d<top;d++){
            visit({a,b,c,d},pass.tol);
            if(best.ambiguous){best=Solution{};best.ambiguous=true;return out;}
            if(best.solved)return out;
        }
    }
    return out;
}
}
/**
 * @brief Solve a narrow field and optionally test the reflected image.
 *
 * @param[in] file (`const std::string&`) Path to the deep binary index.
 * @param[in] obs (`const Observations&`) Detections ordered brightest first.
 * @param[in] w (`int`) Image width in pixels.
 * @param[in] h (`int`) Image height in pixels.
 * @param[in] mirror (`bool`) Also search horizontally reflected coordinates.
 *
 * @return (`DeepResult`) Verified field or an unsolved result if support is insufficient or ambiguous.
 */
DeepResult solveDeep(const std::string& file,const Observations& obs,int w,int h,bool mirror){
    if(obs.size()<15)return {};
#ifdef STARSOLVE_SINGLE_DEEP_CATALOG
    // Each web worker mounts one immutable catalog for its entire lifetime.
    static const Index db(file);
#else
    Index db(file);
#endif
    auto result=search(db,obs,w,h);
    if(mirror){
        auto rev=obs;
        for(auto& o:rev)o.x=w-1-o.x;
        auto second=search(db,rev,w,h);
        if(second.solution.ambiguous||result.solution.ambiguous||(second.solution.solved&&result.solution.solved)){
            result.solution=Solution{};result.solution.ambiguous=true;
        }else if(second.solution.solved){
            result=std::move(second);result.solution.parity=result.solution.camera.parity=-1;
        }
    }
    return result;
}
}
