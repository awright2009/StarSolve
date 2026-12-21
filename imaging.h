#pragma once
#include "sky.h"
#include <opencv2/core.hpp>
namespace sky {
Catalog importCSV(std::istream&,double);
struct Photo {
    cv::Mat gray,color;
    explicit Photo(const std::string& path,bool preprocess=false);
    // Solver pixels to the original raster. Identity for ordinary photos.
    cv::Point2f sourcePoint(double x,double y)const;
    bool goPro=false;
    Observations detect(double threshold=5)const;
    void annotate(const std::string&,const Solution&,const Catalog&,const Observations&,
                  int,bool,bool,const std::string&,std::vector<std::string>)const;
};
void render(const Frame&,unsigned,const std::string&,double,int);
}
namespace sky { Observations detectPeaks(const cv::Mat& gray); }
