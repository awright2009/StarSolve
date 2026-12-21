#pragma once
#include "sky.h"
#include <stdexcept>

namespace sky {
// All directions here must be in the mean equator/equinox of date.
// jd is Julian date UT1 (UTC is only an approximation).
inline double wrap(double a){
    double v=fmod(a,2*pi);
    return v<0?v+2*pi:v;
}
inline double gmst(double jd){
    double d=jd-2451545.,t=d/36525;
    return wrap((280.46061837+360.98564736629*d+.000387933*t*t-t*t*t/38710000)*degree);
}
struct Pointing{
    double ra,dec,roll;
    bool raRollValid;
};
inline Pointing pointing(const Q& q){
    M r=q.toRotationMatrix();
    V z=r.col(2),up=-r.col(1);
    double ra=atan2(z.y(),z.x()),rho=hypot(z.x(),z.y());
    V east(-sin(ra),cos(ra),0),north=z.cross(east);
    return {wrap(ra),atan2(z.z(),rho),atan2(up.dot(east),up.dot(north)),rho>1e-12};
}
struct Site { double latitude,longitude; bool longitudeValid; };
inline Site inferSite(const Q& q,V upCamera,double jd){
    if(!upCamera.allFinite()||upCamera.norm()<1e-12||!std::isfinite(jd))
        throw std::invalid_argument("Invalid vertical or time");
    V z=q*upCamera.normalized();
    double rho=hypot(z.x(),z.y());
    return {atan2(z.z(),rho),wrap(atan2(z.y(),z.x())-gmst(jd)+pi)-pi,rho>1e-12};
}
struct Horizontal { double azimuth,elevation,roll; bool azRollValid; };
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
