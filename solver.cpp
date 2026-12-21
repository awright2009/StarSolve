/**
 * @file solver.cpp
 * @brief Four-star pattern matching, camera fitting and solution verification.
 *
 * Build a search tree of angular separations, propose rotations from matching
 * quads and test each pose against independent detections.
 */

#include "sky.h"
#include <numeric>
#include <set>
#include <stdexcept>

namespace sky {
using Four=std::array<int,4>;
using Rays=std::array<V,4>;
using Six=std::array<double,6>;
/**
 * @brief Measure all distinct pairs in a four-ray pattern.
 *
 * @param[in] r (`const Rays&`) Four unit directions.
 *
 * @return (`Six`) Six angular separations in radians in pair traversal order.
 */
static Six edges(const Rays& r){
    Six e;
    int k=0;
    for(int i=0;i<4;i++)for(int j=0;j<i;j++)e[k++]=angle(r[i],r[j]);
    return e;
}
/**
 * @brief Visit increasing index quadruples until the visitor accepts one.
 *
 * @tparam F Quad visitor type.
 * @param[in] n (`int`) Size of the zero-based index set.
 * @param[in] visit (`F`) Callback taking a Four and returning true to stop.
 *
 * @par Return value
 * None (void).
 */
template<class F> void enumerate(int n,F visit){
    for(int d=3;d<n;d++)for(int c=2;c<d;c++)
    for(int b=1;b<c;b++)for(int a=0;a<b;a++)
        if(visit(Four{a,b,c,d}))return;
}
/**
 * @brief Validate and sort stars by magnitude and build a multiscale pattern index.
 *
 * @param[in] c (`Catalog`) Catalog with unique IDs, finite magnitudes and unit directions.
 * @param[in] narrow (`bool`) Include the additional five-degree cap radius.
 */
Solver::Solver(Catalog c,bool narrow):stars(std::move(c)){
    std::set<uint32_t> unique;
    for(auto& s:stars)
        if(!unique.insert(s.id).second||!std::isfinite(s.magnitude)||
           !(fabs(s.direction.norm()-1)<1e-9))throw std::invalid_argument("Invalid catalog");
    std::stable_sort(stars.begin(),stars.end(),[](const auto&a,const auto&b){return a.magnitude<b.magnitude;});
    std::set<Four> used;
    // Overlapping spherical caps sample local brightness ranks at several scales.
    for(double radius:{5.,8.,14.,22.,34.,48.}){
        if(!narrow&&radius<8)continue;
        double rad=radius*degree,limit=cos(rad);
        int n=int(ceil(11/(rad*rad)));
        for(int i=0;i<n;i++){
            double z=(2.*i+1)/n-1,r=sqrt(1-z*z),t=i*2.399963229728653;
            V axis(r*cos(t),r*sin(t),z);
            std::vector<int> nearIds;
            for(int j=0;j<int(stars.size())&&nearIds.size()<10;j++)
                if(axis.dot(stars[j].direction)>limit)nearIds.push_back(j);
            enumerate(int(nearIds.size()),[&](Four ids){
                Rays rays;
                for(int j=0;j<4;j++){
                    ids[j]=nearIds[ids[j]];
                    rays[j]=stars[ids[j]].direction;
                }
                if(!used.insert(ids).second)return false;
                auto e=edges(rays);
                std::sort(e.begin(),e.end());
                if(e[0]<.025*e[5]||e[5]<.05)return false;
                Pattern p;
                p.ids=ids;
                std::copy(e.begin(),e.end(),p.distances.begin());
                patterns.push_back(p);
                return false;
            });
        }
    }
    build(0,patterns.size(),0);
}
/**
 * @brief Partition patterns recursively by the median along successive edge dimensions.
 *
 * @param[in] lo (`size_t`) First pattern index in the range.
 * @param[in] hi (`size_t`) One past the last pattern index.
 * @param[in] depth (`int`) Tree level used to choose the split coordinate.
 *
 * @par Return value
 * None (void).
 */
void Solver::build(size_t lo,size_t hi,int depth){
    if(lo>=hi)return;
    size_t m=(lo+hi)/2;
    int k=depth%6;
    auto b=patterns.begin();
    std::nth_element(b+lo,b+m,b+hi,[k](const Pattern&a,const Pattern&b){
        return a.distances[k]<b.distances[k];
    });
    build(lo,m,depth+1);build(m+1,hi,depth+1);
}

// Proper rotation only. H maps camera directions into catalog space.
/**
 * @brief Fit a proper rotation to four corresponding direction pairs.
 *
 * @param[in] rays (`const Rays&`) Four camera rays.
 * @param[in] targets (`const Rays&`) Catalog directions in matching order.
 *
 * @return (`Q`) Normalized camera-to-celestial quaternion.
 */
Q attitude(const Rays& rays,const Rays& targets){
    M h=M::Zero();
    for(int i=0;i<4;i++)h+=targets[i]*rays[i].transpose();
    Eigen::JacobiSVD<M> svd(h,Eigen::ComputeFullU|Eigen::ComputeFullV);
    M u=svd.matrixU(),vt=svd.matrixV().transpose();
    if((u*vt).determinant()<0)u.col(2)*=-1;
    return Q(u*vt).normalized();
}
/**
 * @brief Assign detections to projected stars in order of increasing residual.
 *
 * @param[in,out] s (`Solution&`) Candidate pose whose matches and RMS residual are replaced.
 * @param[in] cat (`const Catalog&`) Reference stars.
 * @param[in] obs (`const Observations&`) Detected image points.
 * @param[in] gate (`double`) Maximum match distance in pixels.
 *
 * @return (`int`) Number of catalog stars projected inside the frame.
 */
static int associate(Solution& s,const Catalog& cat,const Observations& obs,double gate){
    auto& cam=s.camera;
    M rt=cam.orientation.toRotationMatrix().transpose();
    std::vector<Match> edges;
    int visible=0;
    for(size_t j=0;j<cat.size();j++){
        V p=rt*cat[j].direction;
        if(p.z()<=0)continue;
        double x,y;
        if(!cam.pixel(p,x,y))continue;
        if(x< -gate||y< -gate||x>=cam.width+gate||y>=cam.height+gate)continue;
        visible++;
        for(size_t i=0;i<obs.size();i++){
            double dx=x-obs[i].x,dy=y-obs[i].y,d=dx*dx+dy*dy;
            if(d<=gate*gate)edges.push_back({i,j,sqrt(d)});
        }
    }
    std::sort(edges.begin(),edges.end(),[](const Match&a,const Match&b){return a.residual<b.residual;});
    std::vector<bool> a(obs.size()),b(cat.size());
    s.matches.clear();
    double err=0;
    for(auto& e:edges)if(!a[e.observedIndex]&&!b[e.catalogIndex]){
        a[e.observedIndex]=b[e.catalogIndex]=true;
        s.matches.push_back(e);err+=e.residual*e.residual;
    }
    s.rms=sqrt(err/std::max<size_t>(1,s.matches.size()));
    return visible;
}
/**
 * @brief Test the number and spatial spread of matches outside the seed quad.
 *
 * @param[in,out] s (`Solution&`) Candidate receiving the independent count and chance estimate when evaluated.
 * @param[in] obs (`const Observations&`) Measured image points.
 * @param[in] seed (`const Four&`) Observation indices used to propose the pose.
 * @param[in] target (`const Four&`) Catalog indices of the seed stars.
 * @param[in] visible (`int`) Number of projected stars in the frame.
 * @param[in] gate (`double`) Matching radius in pixels.
 *
 * @return (`bool`) True if independent matches pass the spread and chance thresholds.
 */
static bool support(Solution& s,const Observations& obs,const Four& seed,const Four& target,int visible,double gate){
    auto& cam=s.camera;
    int mask=0,k=0;
    Eigen::Vector2d mean=Eigen::Vector2d::Zero();
    Eigen::Matrix2d scatter=Eigen::Matrix2d::Zero();
    for(auto& m:s.matches){
        if(std::find(seed.begin(),seed.end(),int(m.observedIndex))!=seed.end()||
           std::find(target.begin(),target.end(),int(m.catalogIndex))!=target.end())continue;
        auto& o=obs[m.observedIndex];
        mask|=1<<((o.x>cam.cx)+2*(o.y>cam.cy));k++;
        Eigen::Vector2d xy(o.x/cam.width,o.y/cam.height);
        Eigen::Vector2d offset=xy-mean;
        mean+=offset/k;
        scatter+=offset*(xy-mean).transpose();
    }
    s.independent=k;
    if(k<8||s.matches.size()<12||!(mask&(mask-1))||scatter.determinant()<.0001*k*k)return false;
    double lambda=double(visible)*obs.size()*pi*gate*gate/cam.width/cam.height;
    s.logChance=k*(1+log(lambda/k))-lambda;
    return k>lambda&&s.logChance< -20;
}
/**
 * @brief Reduce reprojection error by fitting orientation and optionally focal length.
 *
 * @param[in,out] s (`Solution&`) Matched solution whose camera is updated.
 * @param[in] cat (`const Catalog&`) Reference stars for the matches.
 * @param[in] obs (`const Observations&`) Measured image points.
 * @param[in] fixed (`bool`) Hold the focal length constant.
 *
 * @par Return value
 * None (void).
 */
static void refine(Solution& s,const Catalog& cat,const Observations& obs,bool fixed){
    auto& cam=s.camera;
    for(int iter=0;iter<8;iter++){
        Eigen::Matrix4d h=Eigen::Matrix4d::Zero();
        Eigen::Vector4d b=Eigen::Vector4d::Zero();
        for(auto& m:s.matches){
            V p=cam.orientation.conjugate()*cat[m.catalogIndex].direction;
            double x=p.x()/p.z(),y=p.y()/p.z(),f=cam.focalPixels;
            const auto& o=obs[m.observedIndex];
            Eigen::Vector2d e(o.x-cam.cx-f*x,o.y-cam.cy-f*y);
            // Right perturbation R exp([d]x), hence dp = p cross d.
            Eigen::Matrix<double,2,4> j;
            j<<x*y,-1-x*x,y,x,1+y*y,-x*y,-x,y;
            j*=f;
            if(fixed)j.col(3).setZero();
            double w=2.5/std::max(2.5,e.norm());
            h+=w*j.transpose()*j;b+=w*j.transpose()*e;
        }
        if(fixed)h(3,3)=1;
        Eigen::Vector4d d=h.ldlt().solve(b);
        if(!d.allFinite()||d.norm()<1e-14||d.norm()>.2)return;
        V v=d.head<3>();
        if(v.norm()>0)cam.orientation=(cam.orientation*Q(Eigen::AngleAxisd(v.norm(),v.normalized()))).normalized();
        cam.focalPixels*=exp(d[3]);
    }
}
// Local calibration after pose acquisition. Center increments are scaled by f.
// Disallow folds and weakly constrained updates beyond modest crops.
/**
 * @brief Jointly fit pose, focal length, principal point and radial distortion.
 *
 * @param[in,out] s (`Solution&`) Trial solution updated in place, to be discarded on failure.
 * @param[in] cat (`const Catalog&`) Matched reference catalog.
 * @param[in] obs (`const Observations&`) Measured image points.
 *
 * @return (`bool`) True if the fit passes the conditioning and lens checks.
 */
static bool calibrate(Solution& s,const Catalog& cat,const Observations& obs){
    Camera& c=s.camera;
    if(s.matches.size()<30)return false;
    for(int iter=0;iter<12;iter++){
        Eigen::MatrixXd H=Eigen::MatrixXd::Zero(7,7);
        Eigen::VectorXd b=Eigen::VectorXd::Zero(7);
        for(auto m:s.matches){
            V p=c.orientation.conjugate()*cat[m.catalogIndex].direction;
            double x=p.x()/p.z(),y=p.y()/p.z(),f=c.focalPixels;
            Eigen::Vector2d v(x,y);
            double r=v.squaredNorm(),k=1+c.k1*r;
            Eigen::Matrix<double,2,3> A;
            A<<x*y,-1-x*x,y,1+y*y,-x*y,-x;
            Eigen::Matrix<double,2,7> J;
            J.leftCols<3>()=(k*Eigen::Matrix2d::Identity()+2*c.k1*v*v.transpose())*A;
            J.col(3)=k*v;J.col(4)=r*v;J.rightCols<2>().setIdentity();
            J*=f;
            auto o=obs[m.observedIndex];
            Eigen::Vector2d e(o.x-c.cx,o.y-c.cy);
            e-=f*k*v;
            double w=2.5/std::max(2.5,e.norm());
            H+=w*J.transpose()*J;b+=w*J.transpose()*e;
        }
        auto factor=H.ldlt();
        if(!factor.isPositive()||factor.rcond()<1e-9)return false;
        Eigen::VectorXd d=factor.solve(b);
        if(!d.allFinite()||d.norm()>.3)return false;
        if(d.norm()<1e-12)break;
        V v=d.head<3>();
        if(v.norm()>0)c.orientation=(c.orientation*Q(Eigen::AngleAxisd(v.norm(),v.normalized()))).normalized();
        c.cx+=c.focalPixels*d[5];c.cy+=c.focalPixels*d[6];
        c.k1+=d[4];c.focalPixels*=exp(d[3]);
        double rx=c.width*.5+fabs(c.cx-(c.width-1)*.5),ry=c.height*.5+fabs(c.cy-(c.height-1)*.5);
        if(rx>.6*c.width||ry>.6*c.height||fabs(c.k1)>.5||
           c.k1*(rx*rx+ry*ry)/(c.focalPixels*c.focalPixels)<-.14)return false;
    }
    return true;
}

/**
 * @brief Refit a verified central pose using detections across a larger raster.
 *
 * Use progressively smaller association radii. Require independent support
 * beyond the acquisition field before replacing the original solution.
 *
 * @param[in,out] seed (Solution&) Verified pose, unchanged on failure.
 * @param[in] cat (const Catalog&) Stars used for acquisition.
 * @param[in] obs (const Observations&) Full-frame detections in source pixels.
 * @param[in] camera (Camera) Initial lens and geometry of the larger raster.
 * @return (bool) True if the expanded fit passed verification.
 */
bool extendField(Solution& seed,const Catalog& cat,const Observations& obs,Camera camera){
    if(!seed.solved||seed.ambiguous||obs.size()<30)return false;
    Solution trial=seed;
    camera.orientation=seed.camera.orientation;
    trial.camera=camera;
    auto& c=trial.camera;
    Observations points=obs;
    // calibrate() uses a right-handed camera and unreflected pixels.
    if(seed.parity<0){
        for(auto& p:points)p.x=c.width-1-p.x;
        c.cx=c.width-1-c.cx;
    }
    for(double gate:{10.,5.,3.5}){
        associate(trial,cat,points,gate);
        if(!calibrate(trial,cat,points))return false;
    }
    const double gate=3.5;
    int visible=associate(trial,cat,points,gate);
    if(trial.rms>2.0||trial.matches.size()<=seed.matches.size()||
       c.orientation.angularDistance(camera.orientation)>.5*degree||
       fabs(c.focalPixels/camera.focalPixels-1)>.03||fabs(c.k1-camera.k1)>.02)return false;
    Solution outer;
    outer.camera=c;
    for(auto m:trial.matches){
        auto& p=points[m.observedIndex];
        if(hypot(p.x-camera.cx,p.y-camera.cy)>.70*camera.focalPixels)
            outer.matches.push_back(m);
    }
    const Four none{-1,-1,-1,-1};
    if(!support(outer,points,none,none,visible,gate))return false;
    trial.independent=outer.independent;
    trial.logChance=outer.logChance;
    if(seed.parity<0){c.cx=c.width-1-c.cx;c.parity=-1;}
    seed=std::move(trial);
    return true;
}
/**
 * @brief Refine a narrow-field candidate with progressively tighter match radii.
 *
 * @param[in,out] s (`Solution&`) Candidate pose, matches and verification statistics.
 * @param[in] cat (`const Catalog&`) Local catalog around the proposed field.
 * @param[in] obs (`const Observations&`) Detected peaks.
 * @param[in] seed (`const Four&`) Observation indices of the four seed stars.
 * @param[in] ref (`const Four&`) Corresponding local catalog indices.
 *
 * @return (`bool`) True for a supported fit with at least 15 matches and at most 1.1 pixels RMS.
 */
bool verifyDeep(Solution& s,const Catalog& cat,const Observations& obs,const Four& seed,const Four& ref){
    int visible=associate(s,cat,obs,6);
    if(!support(s,obs,seed,ref,visible,6))return false;
    for(double gate:{3.,2.,1.7,1.7}){
        refine(s,cat,obs,false);
        visible=associate(s,cat,obs,gate);
        if(s.matches.size()<12)return false;
    }
    return s.matches.size()>=15&&s.rms<=1.1&&support(s,obs,seed,ref,visible,1.7);
}

/**
 * @brief Identify a star field from image detections and estimate the camera pose.
 *
 * @param[in] obs (`const Observations&`) Detected stars in image coordinates.
 * @param[in] width (`int`) Image width in pixels.
 * @param[in] height (`int`) Image height in pixels.
 * @param[in] opt (`Options`) Focal constraints, seed count, matching radius and lens fit settings.
 *
 * @return (`Solution`) Pose, matches and diagnostics. Check solved and ambiguous before using the pose.
 */
Solution Solver::solve(const Observations& obs,int width,int height,Options opt)const{
    if(width<=0||height<=0||!(opt.minFov>0&&opt.minFov<opt.maxFov&&opt.maxFov<pi)||
       !(opt.gate>0&&std::isfinite(opt.gate))||!(opt.knownFocal>=0&&std::isfinite(opt.knownFocal)))
        throw std::invalid_argument("Invalid camera options");
    for(auto& o:obs)if(!(o.x>=0&&o.x<width&&o.y>=0&&o.y<height&&std::isfinite(o.brightness)))
        throw std::invalid_argument("Invalid centroid");
    Solution best;
    if(obs.size()<12)return best;
    std::vector<int> order(obs.size());
    std::iota(order.begin(),order.end(),0);
    std::stable_sort(order.begin(),order.end(),[&](int i,int j){return obs[i].brightness>obs[j].brightness;});
    bool fixed=opt.knownFocal>0;
    double low=fixed?opt.knownFocal:.5*width/tan(.5*opt.maxFov);
    double high=fixed?low:.5*width/tan(.5*opt.minFov);
    int steps=fixed?0:int(ceil(log(high/low)/.018)),quads=0,candidates=0;
    enumerate(std::min(int(obs.size()),opt.maxBright),[&](Four seed){
        quads++;
        for(int& i:seed)i=order[i];
        Camera cam(width,height);
        Rays rays;
        auto compute=[&](double f){
            cam.focalPixels=f;
            for(int i=0;i<4;i++)rays[i]=cam.ray(obs[seed[i]]);
            auto e=edges(rays);std::sort(e.begin(),e.end());return e;
        };
        std::set<Four> tried;
        for(int step=0;step<=steps;step++){
            double focal=fixed?low:low*exp(log(high/low)*step/steps);
            Six q=compute(focal),tol;
            for(int i=0;i<6;i++)tol[i]=.010*q[i]+8/focal;
            auto check=[&](const Pattern& pattern){
                auto& d=pattern.distances;
                for(int i=0;i<6;i++)if(fabs(q[i]-d[i])>tol[i])return;
                if(!tried.insert(pattern.ids).second)return;
                double f=focal;
                // Scalar Gauss-Newton on sorted spherical separations.
                if(!fixed)for(int iter=0;iter<4;iter++){
                    Six a=compute(f),b=compute(f*1.00001);
                    double num=0,den=0;
                    for(int i=0;i<6;i++){
                        double g=(b[i]-a[i])*1e5;
                        num+=g*(d[i]-a[i]);den+=g*g;
                    }
                    if(den<1e-15)return;
                    f=std::max(low,std::min(high,f*exp(num/den)));
                }
                auto sorted=compute(f);
                for(int i=0;i<6;i++)if(fabs(sorted[i]-d[i])*f>8)return;
                auto e=edges(rays);
                Four ids=pattern.ids;
                do{
                    Rays target;
                    for(int i=0;i<4;i++)target[i]=stars[ids[i]].direction;
                    auto t=edges(target);
                    double sum=0;
                    for(int i=0;i<6;i++)sum+=(t[i]-e[i])*(t[i]-e[i]);
                    if(sum*f*f>6*25)continue;
                    cam.orientation=attitude(rays,target);
                    double err=0;
                    for(int i=0;i<4;i++)err+=(cam.orientation*rays[i]-target[i]).squaredNorm();
                    if(err*f*f>144)continue;
                    candidates++;
                    Solution s;s.camera=cam;
                    double gate=opt.gate*1.5;
                    int visible=associate(s,stars,obs,gate);
                    if(!support(s,obs,seed,ids,visible,gate))continue;
                    for(int pass=0;pass<12;pass++){
                        Camera previous=s.camera;
                        double previousGate=gate;
                        refine(s,stars,obs,fixed);
                        gate=opt.gate;
                        // Matches are distance sorted. For Gaussian centroids the
                        // median radial error is sigma * sqrt(2 log 2).
                        if(pass>0&&!s.matches.empty())
                            gate=std::min(gate,std::max(.1,3.5*s.matches[s.matches.size()/2].residual));
                        visible=associate(s,stars,obs,gate);
                        if(pass>=2&&fabs(gate-previousGate)<1e-6&&
                           previous.orientation.angularDistance(s.camera.orientation)<1e-10&&
                           fabs(previous.focalPixels-s.camera.focalPixels)<1e-7)break;
                    }
                    if(opt.fitLens&&!fixed&&s.matches.size()>=30){
                        Solution trial=s;
                        int count=visible;
                        bool valid=true;
                        for(int j=0;j<4;j++){
                            if(!calibrate(trial,stars,obs)){valid=false;break;}
                            count=associate(trial,stars,obs,gate);
                        }
                        if(valid&&trial.matches.size()>=.98*s.matches.size()&&trial.rms<s.rms&&
                           support(trial,obs,seed,ids,count,gate)){
                            s=trial;visible=count;
                        }
                    }
                    if(!support(s,obs,seed,ids,visible,gate)||s.rms>3.5||
                       s.camera.focalPixels<low-1e-7||s.camera.focalPixels>high+1e-7)continue;
                    s.solved=true;
                    if(best.solved&&best.camera.orientation.angularDistance(s.camera.orientation)>1e-3&&
                       std::min(best.matches.size(),s.matches.size())>=.9*std::max(best.matches.size(),s.matches.size())){
                        best.ambiguous=true;
                        return;
                    }
                    if(!best.ambiguous&&(s.matches.size()>best.matches.size()||
                       (s.matches.size()==best.matches.size()&&s.rms<best.rms)))best=s;
                }while(std::next_permutation(ids.begin(),ids.end()));
            };
            auto search=[&](auto&& self,size_t l,size_t h,int depth)->void{
                if(l>=h)return;
                int k=depth%6;
                size_t m=(l+h)/2;
                double delta=patterns[m].distances[k]-q[k];
                if(fabs(delta)<=tol[k])check(patterns[m]);
                if(delta>=-tol[k])self(self,l,m,depth+1);
                if(delta<=tol[k])self(self,m+1,h,depth+1);
            };
            search(search,0,patterns.size(),0);
        }
        return best.solved;
    });
    if(best.ambiguous){best=Solution{};best.ambiguous=true;}
    best.quads=quads;best.candidates=candidates;
    return best;
}
}




