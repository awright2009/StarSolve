/**
 * @file astronomy.h
 * @brief Sidereal time, celestial pointing and local sky coordinates.
 *
 * Use mean equator and equinox of date for Earth-relative calculations. Times are
 * Julian dates in UT1. UTC is an approximation.
 */

#pragma once
#include "sky.h"
#include <stdexcept>

namespace sky {
// All directions here must be in the mean equator/equinox of date.
// jd is Julian date UT1 (UTC is only an approximation).
/**
 * @brief Normalize an angle to one positive revolution.
 *
 * @param[in] a (`double`) Angle in radians.
 *
 * @return (`double`) Angle in radians from zero inclusive to two pi exclusive.
 */
inline double wrap(double a){
    double v=fmod(a,2*pi);
    return v<0?v+2*pi:v;
}
/**
 * @brief Compute Greenwich mean sidereal time.
 *
 * @param[in] jd (`double`) Julian date in UT1.
 *
 * @return (`double`) Sidereal angle in radians.
 */
inline double gmst(double jd){
    double d=jd-2451545.,t=d/36525;
    return wrap((280.46061837+360.98564736629*d+.000387933*t*t-t*t*t/38710000)*degree);
}
struct Pointing{
    double ra,dec,roll;
    bool raRollValid;
};
/**
 * @brief Express camera orientation as equatorial pointing and image roll.
 *
 * @param[in] q (`const Q&`) Camera-to-celestial rotation.
 *
 * @return (`Pointing`) Right ascension, declination and roll in radians with a pole validity flag.
 */
inline Pointing pointing(const Q& q){
    M r=q.toRotationMatrix();
    V z=r.col(2),up=-r.col(1);
    double ra=atan2(z.y(),z.x()),rho=hypot(z.x(),z.y());
    V east(-sin(ra),cos(ra),0),north=z.cross(east);
    return {wrap(ra),atan2(z.z(),rho),atan2(up.dot(east),up.dot(north)),rho>1e-12};
}
struct Site { double latitude,longitude; bool longitudeValid; };
/**
 * @brief Estimate observer location from the local vertical and sidereal time.
 *
 * @param[in] q (`const Q&`) Camera-to-equatorial rotation of date.
 * @param[in] upCamera (`V`) Nonzero upward vector in camera axes.
 * @param[in] jd (`double`) Julian date in UT1.
 *
 * @return (`Site`) Latitude and east longitude in radians with a longitude validity flag.
 */
inline Site inferSite(const Q& q,V upCamera,double jd){
    if(!upCamera.allFinite()||upCamera.norm()<1e-12||!std::isfinite(jd))
        throw std::invalid_argument("Invalid vertical or time");
    V z=q*upCamera.normalized();
    double rho=hypot(z.x(),z.y());
    return {atan2(z.z(),rho),wrap(atan2(z.y(),z.x())-gmst(jd)+pi)-pi,rho>1e-12};
}
struct Horizontal { double azimuth,elevation,roll; bool azRollValid; };
/**
 * @brief Resolve camera pointing against the observer's horizon.
 *
 * @param[in] q (`const Q&`) Camera-to-equatorial rotation of date.
 * @param[in] jd (`double`) Julian date in UT1.
 * @param[in] latitude (`double`) Observer latitude in radians.
 * @param[in] longitude (`double`) East-positive longitude in radians.
 *
 * @return (`Horizontal`) Azimuth east of north, elevation and roll in radians with a zenith/nadir validity flag.
 */
inline Horizontal horizontal(const Q& q,double jd,double latitude,double longitude){
    if(!std::isfinite(jd)||!std::isfinite(longitude)||!(fabs(latitude)<=pi/2))
        throw std::invalid_argument("Invalid site or time");
    double t=gmst(jd)+longitude;
    V up(cos(latitude)*cos(t),cos(latitude)*sin(t),sin(latitude));
    V east(-sin(t),cos(t),0),north=up.cross(east);
    V z=q*V::UnitZ(),cameraUp=q*(-V::UnitY());
    double e=z.dot(east),n=z.dot(north),rho=hypot(e,n);
    V right=up.cross(z);
    return {wrap(atan2(e,n)),atan2(z.dot(up),rho),
            atan2(cameraUp.dot(right),cameraUp.dot(z.cross(right))),rho>1e-12};
}
}
