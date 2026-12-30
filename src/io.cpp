#include "da.hpp"
#include <fstream>
#include <cmath>
#include <stdexcept>
namespace da {
static void require(bool x,const std::string& m){if(!x)throw std::runtime_error(m);}
static void validId(const std::string& id){require(!id.empty() && id.find_first_not_of("abcdefghijklmnopqrstuvwxyzABCDEFGHIJKLMNOPQRSTUVWXYZ0123456789_-")==std::string::npos,"Invalid instance identifier");}
Instance readInstance(const std::string& filename, const std::string& id) {
    std::ifstream input(filename.c_str()); require(bool(input), "Cannot open " + filename);
    Instance in; in.id = id; validId(id);
    std::string marker;
    require(bool(input >> in.users >> in.channels >> in.rates) && in.users > 0 && in.channels > 0 && in.rates > 0,
            "Invalid dimensions: " + filename);
    const std::size_t cells = std::size_t(in.users) * in.channels;
    require(cells / std::size_t(in.users) == std::size_t(in.channels) && cells <= 100000000,
            "Excessive or overflowing instance dimensions: " + filename);
    require(in.rates <= 1000000, "Excessive rate dimension");
    in.rate.resize(in.rates);
    for (int r = 0; r < in.rates; ++r) {
        require(bool(input >> in.rate[r]) && std::isfinite(in.rate[r]) && in.rate[r] > 0 &&
                (!r || in.rate[r] > in.rate[r - 1]), "Invalid rate values: " + filename);
    }
    in.weight.resize(in.users); in.demand.resize(in.users);
    for (int i = 0; i < in.users; ++i) {
        int index = 0;
        require(bool(input >> index >> in.weight[i] >> in.demand[i]) && index == i + 1 &&
                std::isfinite(in.weight[i]) && in.weight[i] > 0 && std::isfinite(in.demand[i]) && in.demand[i] >= 0,
                "Invalid user row: " + filename);
    }
    in.maxRate.resize(cells);
    for (int& value : in.maxRate)
        require(bool(input >> value) && value >= 0 && value <= in.rates, "Invalid support index: " + filename);
    require(!(input >> marker), "Unexpected trailing input: " + filename);
    require(!input.bad(), "Read failed: " + filename);
    return in;
}

}
