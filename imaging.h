/**
 * @file imaging.h
 * @brief Image loading, star detection, synthetic rendering and annotation interfaces.
 *
 * Photo keeps the grayscale detection view separate from the color raster used to
 * draw results.
 */

#pragma once
#include "sky.h"
#include <opencv2/core.hpp>
namespace sky {
Catalog importCSV(std::istream&,double);
struct Marker;
struct Photo {
    cv::Mat gray,color;
    explicit Photo(const std::string& path,bool preprocess=false);
    /** @brief Prepare a decoded BGR raster with the same pipeline as a photo file. */
    explicit Photo(cv::Mat raw,bool preprocess=false);
    // Solver pixels to the original raster. Identity for ordinary photos.
    cv::Point2f sourcePoint(double x,double y)const;
    bool goPro=false,fullFrame=false;
    bool expand(Solution& seed,const Catalog& cat,Observations& obs,double threshold);
    Observations detect(double threshold=5)const;
    void annotate(const std::string&,const Solution&,const Catalog&,const Observations&,
                  int,bool,bool,const std::string&,std::vector<std::string>,const std::vector<Marker>&)const;
};
void render(const Frame&,unsigned,const std::string&,double,int);
}
namespace sky { Observations detectPeaks(const cv::Mat& gray); }
