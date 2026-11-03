#include "io.h"
#include <cstdint>
#include <limits>
#include <ostream>
#include <fstream>
#include <iostream>
#include <stdexcept>

// Binary layout (unchanged): a 32-bit unsigned length, then the values; for matrices the row count and then
// every row as length + values. Lengths above 2^32 - 1 are rejected instead of being truncated (C5-36).
namespace dataio_detail {
inline uint32_t CheckedLength(size_t length) {
    if (length > std::numeric_limits<uint32_t>::max()) {
        throw std::length_error("DataIO: more than 2^32 - 1 elements cannot be written in this format");
    }
    return static_cast<uint32_t>(length);
}
inline void CheckStream(const std::ios& stream, const std::string& path, const char* what) {
    if (!stream) {
        throw std::runtime_error(std::string("DataIO: ") + what + " " + path);
    }
}
} // namespace dataio_detail

// This writes a vector of trivial data types.
template<typename T>
void DataIO<T>::WriteTrivial(const std::string& s, const std::vector<T>& data )
{
    std::ofstream out(s, std::ios::out | std::ios::binary);
    dataio_detail::CheckStream(out, s, "cannot write");
    const uint32_t len = dataio_detail::CheckedLength(data.size());
    out.write( reinterpret_cast<const char*>(&len), sizeof(len) );
    out.write( reinterpret_cast<const char*>(data.data()), static_cast<std::streamsize>(len * sizeof(T)) ); // data(): &data[0] is UB when empty
    dataio_detail::CheckStream(out, s, "cannot write");
}

// This reads a vector of trivial data types.
template<typename T>
void DataIO<T>::ReadTrivial(const std::string& s, std::vector<T>& data )
{
    std::ifstream in(s, std::ios::in | std::ios::binary);
    dataio_detail::CheckStream(in, s, "cannot read");
    uint32_t len = 0;
    in.read( reinterpret_cast<char*>(&len), sizeof(len) );
    dataio_detail::CheckStream(in, s, "truncated file");
    data.resize(len);
    if( len > 0 ) in.read( reinterpret_cast<char*>(data.data()), static_cast<std::streamsize>(len * sizeof(T)) );
    dataio_detail::CheckStream(in, s, "truncated file");
}

template<typename T>
void DataIO<T>::WriteTrivialMatrix(const std::string& s, const std::vector<std::vector<T>>& data ){
    std::ofstream out(s, std::ios::out | std::ios::binary);
    dataio_detail::CheckStream(out, s, "cannot write");
    uint32_t len = dataio_detail::CheckedLength(data.size());
    out.write( reinterpret_cast<const char*>(&len), sizeof(len) );
    for (auto const & dat : data) {
        len = dataio_detail::CheckedLength(dat.size());
        out.write( reinterpret_cast<const char*>(&len), sizeof(len) );
        out.write( reinterpret_cast<const char*>(dat.data()), static_cast<std::streamsize>(len * sizeof(T)) );
    }
    dataio_detail::CheckStream(out, s, "cannot write");
}
template<typename T>
void DataIO<T>::ReadTrivialMatrix(const std::string& s, std::vector<std::vector<T>>& data ){
    std::ifstream in(s, std::ios::in | std::ios::binary);
    dataio_detail::CheckStream(in, s, "cannot read");
    uint32_t len = 0;
    uint32_t dat_len = 0;
    in.read( reinterpret_cast<char*>(&len), sizeof(len) );
    dataio_detail::CheckStream(in, s, "truncated file");
    data.assign(len, std::vector<T>());
    for (uint32_t i = 0; i < len; ++i) {
        in.read( reinterpret_cast<char*>(&dat_len), sizeof(dat_len) );
        dataio_detail::CheckStream(in, s, "truncated file");
        // read in place (the old code copied every row)
        data[i].resize(dat_len);
        if( dat_len > 0 ) {
            in.read(reinterpret_cast<char*>(data[i].data()), static_cast<std::streamsize>(dat_len * sizeof(T)));
            dataio_detail::CheckStream(in, s, "truncated file");
        }
    }
}

// C5-36: this was a free function template, so DataIO<T>::ToLatexTable was declared but never defined
template<typename T>
void DataIO<T>::ToLatexTable(const std::string& path, const std::vector<std::vector<T>>& data){
    std::ofstream out(path, std::ios::out);
    dataio_detail::CheckStream(out, path, "cannot write");
    for (auto & x : data) {
        for (size_t counter = 0; counter < x.size(); ++counter) {
            out << x[counter] << (counter + 1 != x.size() ? " & " : " \\\\\n");
        }
    }
}
