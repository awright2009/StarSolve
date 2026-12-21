/**
 * @file catalog.cpp
 * @brief Catalog import and binary storage for the wide-field solver.
 *
 * Validate HYG or degree-based CSV records and persist the star list together with
 * its four-star search index.
 */

#include "sky.h"
#include <fstream>
#include <set>
#include <sstream>
#include <stdexcept>

namespace sky {
namespace {
/**
 * @brief Write a binary index field in its native representation.
 *
 * @tparam T Binary field type.
 * @param[out] o (`std::ostream&`) Destination index stream.
 * @param[in] x (`const T&`) Field value to serialize.
 *
 * @par Return value
 * None (void).
 */
template<class T> void put(std::ostream& o,const T& x){
    o.write(reinterpret_cast<const char*>(&x),sizeof x);
}
/**
 * @brief Read one fixed-size binary field and reject truncated input.
 *
 * @tparam T Binary field type.
 * @param[in] i (`std::istream&`) Source index stream.
 *
 * @return (`T`) Decoded field value.
 */
template<class T> T get(std::istream& i){
    T x{};
    if(!i.read(reinterpret_cast<char*>(&x),sizeof x))throw std::runtime_error("Truncated index");
    return x;
}
/**
 * @brief Validate a numeric catalog field.
 *
 * @param[in] v (`const std::string&`) CSV field text.
 *
 * @return (`double`) Finite value parsed from the entire field.
 */
double number(const std::string& v){
    size_t end;
    double x=std::stod(v,&end);
    if(end!=v.size()||!std::isfinite(x))throw std::runtime_error("Invalid catalog value");
    return x;
}
/**
 * @brief Split a CSV record while respecting quoted commas and doubled quotes.
 *
 * @param[in] row (`const std::string&`) Single CSV record.
 *
 * @return (`std::vector<std::string>`) Decoded fields in column order.
 */
std::vector<std::string> fields(const std::string& row){
    std::vector<std::string> a(1);
    bool quoted=false;
    for(size_t i=0;i<row.size();i++){
        char c=row[i];
        if(c=='"'){
            if(quoted&&i+1<row.size()&&row[i+1]=='"'){a.back()+='"';i++;}
            else quoted=!quoted;
        }else if(!quoted&&c==',')a.emplace_back();
        else a.back()+=c;
    }
    if(quoted)throw std::runtime_error("Bad CSV quote");
    return a;
}
}
/**
 * @brief Import catalog stars and convert equatorial coordinates to unit vectors.
 *
 * @param[in] in (`std::istream&`) HYG or degree-based CSV stream including its header.
 * @param[in] limit (`double`) Faintest magnitude to retain, inclusive.
 *
 * @return (`Catalog`) Accepted stars with unique identifiers and apparent magnitudes.
 */
Catalog importCSV(std::istream& in,double limit){
    std::string line;
    std::getline(in,line);
    auto h=fields(line);
    bool hyg=h.size()>13&&h[1]=="hip"&&h[7]=="ra"&&h[13]=="mag";
    if(!hyg&&line!="id,ra_deg,dec_deg,mag,name")throw std::runtime_error("Expected HYG or id,ra_deg,dec_deg,mag,name");
    Catalog c;
    std::set<uint32_t> unique;
    while(std::getline(in,line)){
        if(line.empty())continue;
        auto a=fields(line);
        if(a.size()<(hyg?14:5))throw std::runtime_error("Short CSV row");
        if(hyg&&a[1].empty())continue;
        double mag=number(a[hyg?13:3]);
        if(mag>limit)continue;
        double id=number(a[hyg?1:0]),ra=number(a[hyg?7:1])*(hyg?15:1),dec=number(a[hyg?8:2]);
        if(id<1||id>4294967295.||id!=floor(id)||ra<0||ra>360||fabs(dec)>90)
            throw std::runtime_error("Catalog value out of bounds");
        if(!unique.insert(uint32_t(id)).second){
            if(hyg)continue;
            throw std::runtime_error("Duplicate catalog ID");
        }
        ra*=degree;dec*=degree;
        c.push_back({uint32_t(id),a[hyg?6:4],V(cos(dec)*cos(ra),cos(dec)*sin(ra),sin(dec)),mag});
    }
    if(!in.eof()||c.size()<12)throw std::runtime_error("Incomplete or insufficient catalog");
    return c;
}
/**
 * @brief Serialize the catalog and pattern index in SSJ20001 format.
 *
 * @param[out] out (`std::ostream&`) Binary destination stream.
 *
 * @par Return value
 * None (void).
 */
void Solver::save(std::ostream& out)const{
    out.write("SSJ20001",8);
    put(out,uint32_t(stars.size()));put(out,uint32_t(patterns.size()));
    for(auto& a:stars){
        put(out,a.id);put(out,a.magnitude);
        for(int i=0;i<3;i++)put(out,a.direction[i]);
        if(a.name.size()>1024)throw std::runtime_error("Name too long");
        put(out,uint32_t(a.name.size()));out.write(a.name.data(),a.name.size());
    }
    for(auto& p:patterns){
        for(int i:p.ids)put(out,uint32_t(i));
        for(float x:p.distances)put(out,x);
    }
    if(!out)throw std::runtime_error("Index write failed");
}
/**
 * @brief Load and validate a previously built SSJ20001 solver index.
 *
 * @param[in] in (`std::istream&`) Binary stream positioned at the index header.
 */
Solver::Solver(std::istream& in){
    if(get<std::array<char,8>>(in)!=std::array<char,8>{'S','S','J','2','0','0','0','1'})
        throw std::runtime_error("Unknown index format");
    auto n=get<uint32_t>(in),m=get<uint32_t>(in);
    if(n<12||n>3000000||!m||m>5000000)throw std::runtime_error("Invalid index counts");
    std::set<uint32_t> ids;
    for(unsigned k=0;k<n;k++){
        CatalogStar a;
        a.id=get<uint32_t>(in);a.magnitude=get<double>(in);
        for(int j=0;j<3;j++)a.direction[j]=get<double>(in);
        auto len=get<uint32_t>(in);
        if(len>1024||!ids.insert(a.id).second||!std::isfinite(a.magnitude)||
           !(fabs(a.direction.norm()-1)<1e-9))throw std::runtime_error("Invalid index star");
        a.name.resize(len);
        if(len)in.read(&a.name[0],len);
        stars.push_back(a);
    }
    for(unsigned k=0;k<m;k++){
        Pattern p;
        for(auto& i:p.ids){
            auto index=get<uint32_t>(in);
            if(index>=n)throw std::runtime_error("Invalid index key");
            i=int(index);
        }
        for(float& d:p.distances){
            d=get<float>(in);
            if(!(d>=0&&d<=pi))throw std::runtime_error("Invalid pattern");
        }
        patterns.push_back(p);
    }
}
}
