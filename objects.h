/** @file objects.h
 * @brief Post-solve object associations in the original image coordinates.
 */
#pragma once
#include "imaging.h"
namespace sky {
struct Marker {
    std::string kind, name;
    cv::Point2f point;
    double radius, error;
    cv::Point2f start{},end{};
    int flashes=0;
};
/** @brief Return the midpoint Julian date from a timezone-qualified JPEG, or zero. */
double photoTime(const std::string& path);
/** @brief Return exclusive candidate annotations for a verified solve.
 * @param image Original color raster and mapping.
 * @param s Verified solution.
 * @param obs Solver detections.
 * @param jd Mid-exposure Julian date, or zero to skip ephemerides.
 * @param unknown Include unassociated detections.
 * @param trails Search for strobed tracks within one exposure.
 * @param previous Earlier fixed-camera image, or empty to skip motion.
 */
std::vector<Marker> identifyRaster(const Photo& image,const Solution& s,const Observations& obs,
                                   double jd,bool unknown,const cv::Mat& previous,bool trails);
/** @brief File adapter for a previous frame on desktop. */
std::vector<Marker> identify(const Photo& image,const Solution& s,const Observations& obs,
                             double jd,bool unknown,const std::string& previous,bool trails=false);
}
