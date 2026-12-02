// MULTI-SOURCE MODIFICATION: Describe source boxes without requiring CUDA headers.
#ifndef PAR2_GEOMETRY_BOX_H
#define PAR2_GEOMETRY_BOX_H

#include <cmath>

namespace par2
{
    template<typename T>
    struct Pt
    {
        T x, y, z;
    };

    template<typename T>
    struct Box
    {
        Pt<T> p1;
        Pt<T> p2;

        // MULTI-SOURCE MODIFICATION: Equal corners support point sources; reject
        // nonfinite coordinates and reversed bounds before initializing particles.
        bool valid() const
        {
            return std::isfinite(p1.x) && std::isfinite(p1.y) && std::isfinite(p1.z) &&
                   std::isfinite(p2.x) && std::isfinite(p2.y) && std::isfinite(p2.z) &&
                   p1.x <= p2.x && p1.y <= p2.y && p1.z <= p2.z;
        }
    };
}

#endif
