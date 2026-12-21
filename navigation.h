/**
 * @file navigation.h
 * @brief Timestamp conversion and precession for observation-time pointing.
 *
 * Convert a zoned timestamp to a Julian date and rotate J2000 directions to the
 * mean equatorial frame at that date.
 */

#pragma once
#include "astronomy.h"
#include <regex>
namespace sky {
/**
 * @brief Parse a Gregorian timestamp and apply its time zone offset.
 *
 * @param[in] iso (`const std::string&`) ISO timestamp ending in Z or a signed hours and minutes offset.
 *
 * @return (`double`) UTC Julian date including fractional days.
 */
inline double julian(const std::string& iso){
    std::smatch m;
    if(!std::regex_match(iso,m,std::regex(R"((\d{4})-(\d\d)-(\d\d)T(\d\d):(\d\d):(\d\d(?:\.\d+)?)(Z|([+-])(\d\d):(\d\d)))")))
        throw std::invalid_argument("Use YYYY-MM-DDTHH:MM:SSZ or explicit UTC offset");
    int y=stoi(m[1]),month=stoi(m[2]),d=stoi(m[3]),h=stoi(m[4]),min=stoi(m[5]);
    double sec=stod(m[6]);
    int lengths[]={31,28,31,30,31,30,31,31,30,31,30,31};
    if(y%4==0&&(y%100!=0||y%400==0))lengths[1]++;
    if(y<1600||month<1||month>12||d<1||d>lengths[month-1]||h>23||min>59||sec>=60)
        throw std::invalid_argument("Invalid date or time");
    if(m[8].matched){
        int a=stoi(m[9]),b=stoi(m[10]);
        if(a>23||b>59)throw std::invalid_argument("Invalid offset");
        min-=(m[8]=="+"?1:-1)*(60*a+b);
    }
    if(month<=2){month+=12;y--;}
    int a=y/100;
    return floor(365.25*(y+4716))+floor(30.6001*(month+1))+d+2-a+a/4-1524.5+
           (h*3600+min*60+sec)/86400.;
}
// IAU 1976 J2000 -> mean equator and equinox of date, active rotations.
/**
 * @brief Compute the IAU 1976 precession rotation.
 *
 * @param[in] jd (`double`) Julian date of the observation.
 *
 * @return (`Q`) Active rotation from J2000 to the mean equator and equinox of date.
 */
inline Q precess(double jd){
    double t=(jd-2451545.)/36525.,u=degree/3600*t;
    double zeta=u*(2306.2181+t*(.30188+.017998*t));
    double z=u*(2306.2181+t*(1.09468+.018203*t));
    double theta=u*(2004.3109-t*(.42665+.041833*t));
    return Eigen::AngleAxisd(z,V::UnitZ())*Eigen::AngleAxisd(-theta,V::UnitY())*Eigen::AngleAxisd(zeta,V::UnitZ());
}
}
