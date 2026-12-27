#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>

namespace {
constexpr int count = 6;
using Axis = std::array<int, count>;
using Matrix = std::array<Axis, count>;

struct Strip {
    Axis xlo, xhi, sign;
    Matrix pair_axis, initial_order;
    int distance, width;
    bool has_relation;
};

struct Orders {
    std::array<Axis, 720> indices;
    int size = 0;
};

int gap(int d, int ax) {
    const std::int64_t square = std::int64_t(d)*d - std::int64_t(ax)*ax;
    if (square <= 0) {
        return 0;
    }
    auto root = static_cast<std::int64_t>(std::sqrt(double(square)));
    while ((root+1)*(root+1)<=square) {
        ++root;
    }
    while (root*root>square) {
        --root;
    }
    return int(root);
}

Matrix bounds(const Strip& g, const Axis& lo, const Axis& hi) {
    Axis min_advance, max_advance;
    for (int i=0; i<count; ++i) {
        min_advance[i] = g.sign[i]>0 ? lo[i] : -hi[i];
        max_advance[i] = g.sign[i]>0 ? hi[i] : -lo[i];
    }
    Matrix span{};
    for (int i=0; i<count; ++i) {
        for (int j=0; j<i; ++j) {
            int axial_ij = max_advance[i]-min_advance[j];
            int axial_ji = max_advance[j]-min_advance[i];
            int upper_ij = g.xhi[i]-g.xlo[j];
            int upper_ji = g.xhi[j]-g.xlo[i];
            if (g.has_relation) {
                upper_ij=std::min(upper_ij,g.pair_axis[i][j]);
                upper_ji=std::min(upper_ji,g.pair_axis[j][i]);
            }
            int ax = std::max(upper_ij+axial_ij, upper_ji+axial_ji);
            span[i][j] = span[j][i] = gap(g.distance, ax);
        }
    }
    return span;
}

bool fits(const Strip& g, const Axis& order, const Matrix& span) {
    Axis bottom{};
    for (int r=1; r<count; ++r) {
        for (int a=0; a<r; ++a) {
            bottom[r] = std::max(bottom[r], bottom[a]+span[order[r]][order[a]]);
        }
        if (bottom[r]>g.width) {
            return false;
        }
    }
    return true;
}

Orders initial_orders(const Strip& g, const Axis& caps) {
    const Matrix span = bounds(g, Axis{}, caps);
    Axis order{0,1,2,3,4,5};
    Orders result;
    do {
        bool compatible = true;
        for (int i=0; i<count; ++i) {
            for (int j=0; j<i; ++j) {
                if (g.initial_order[order[i]][order[j]] && span[order[i]][order[j]]>0) {
                    compatible = false;
                }
            }
        }
        if (compatible) {
            result.indices[result.size++] = order;
        }
    } while (std::next_permutation(order.begin(),order.end()));
    return result;
}

bool visit(const Strip& g, const Axis& lo, const Axis& hi,
           const Orders& old, int depth, bool face, int& budget, int& visits) {
    if (budget<=0) {
        return false;
    }
    --budget;
    ++visits;
    const Matrix span = bounds(g,lo,hi);
    Orders current;
    for (int j=0; j<old.size; ++j) {
        if (fits(g,old.indices[j],span)) {
            current.indices[current.size++] = old.indices[j];
        }
    }
    if (!current.size) {
        return true;
    }
    if (depth==0) {
        return false;
    }
    int axis = 0;
    for (int j=1; j<count; ++j) {
        if (hi[j]-lo[j]>hi[axis]-lo[axis]) {
            axis = j;
        }
    }
    int middle = (lo[axis]+hi[axis])/2;
    if (middle==lo[axis]) {
        return false;
    }
    if (face) {
        auto low_point = bounds(g,lo,lo);
        auto high_point = bounds(g,hi,hi);
        for (int j=0; j<current.size; ++j) {
            if (fits(g,current.indices[j],low_point) || fits(g,current.indices[j],high_point)) {
                return false;
            }
        }
    }
    Axis left = hi, right = lo;
    left[axis] = right[axis] = middle;
    return visit(g,lo,left,current,depth-1,false,budget,visits)
        && visit(g,right,hi,current,depth-1,false,budget,visits);
}
}  // namespace

extern "C" void test_progress_box(const int* raw, const int* cap_values,
                                  int depth, int* budget, int* visits) {
    Strip g;
    std::copy(raw, raw+count, g.xlo.begin());
    std::copy(raw+count, raw+2*count, g.xhi.begin());
    std::copy(raw+2*count, raw+3*count, g.sign.begin());
    int offset=3*count;
    g.distance=raw[offset++];
    g.width=raw[offset++];
    g.has_relation=raw[offset++]!=0;
    for (auto& row : g.pair_axis) {
        std::copy(raw+offset,raw+offset+count,row.begin());
        offset += count;
    }
    for (auto& row : g.initial_order) {
        std::copy(raw+offset,raw+offset+count,row.begin());
        offset += count;
    }
    Axis caps;
    std::copy(cap_values,cap_values+count,caps.begin());
    const Orders orders = initial_orders(g,caps);
    for (int i=0; i<count; ++i) {
        Axis lo{};
        lo[i] = caps[i];
        int seen = 0;
        const bool ok = visit(g,lo,caps,orders,depth,true,*budget,seen);
        visits[i] = ok ? seen : -seen;
    }
}
