#ifndef TABLES_H
#define TABLES_H

#include <bcfio.h>
#include <stats.h>
#include <Rcpp.h>

#include <utility>// std::move
#include <memory>
#include <new>
#include <vector>
#include <map>

#include <cstdint>
#include <cstring>


constexpr uint32_t DEFAULT_TABLE_SIZE = 100000;

// TODO add template constrait for StatTable to be either
// ContigFstatTable, ContigEBlupRecords, and anyother structs I add



// @brief Table of statistical records computed for a contig
// @description
struct ContigFstatTable {
    ContigFstatTable()                                      = delete;
    ContigFstatTable(const ContigFstatTable&)               = delete;
    ContigFstatTable& operator=(const ContigFstatTable&)    = delete;
    ContigFstatTable(ContigFstatTable&&)                    = delete;
    ContigFstatTable& operator=(ContigFstatTable&&)         = delete;

    ~ContigFstatTable();

    static std::unique_ptr<ContigFstatTable> init(const char* contig);

    void update(Fstat);

    Rcpp::NumericMatrix to_r() const;
    Rcpp::String contig_r_str() const;

private:
    const char* ctg_name_;

    std::vector<int64_t> pos_;
    std::vector<Fstat> records_;

    ContigFstatTable(const char* ctg_name,
            std::vector<int64_t>&& pos,
            std::vector<Fstat>&& records):
        ctg_name_(ctg_name),
        pos_(std::move(pos)),
        records_(std::move(records)) {};
};

typedef std::unique_ptr<ContigFstatTable> ctg_fstat_tab_t;


// struct ContigEBlupTable {
//     Rcpp::NumericMatrix to_r() const;
// 
//     const char* ctg_name;
//     std::vector<int64_t> pos;
// };

// typedef std::unique_ptr<ContigFstatTable> ctg_fstat_tab_t;

// @brief Hold statistical data records across contigs
// @description The StatsTables holds statistical analysis records
//  of type T for a collection of contigs.  The acceptable types T 
//  are ContigFstatTable and ContigEBlupTable.  THe results computed
//  for any one contig are accessed by htslib rid using C++ STL 
//  mapping.
template <typename T>
struct StatsTables {
    T* get_table(const bcfio::Bcf* bid, uint32_t ctg_rid);
    Rcpp::List to_r() const;

    std::map<uint32_t, std::unique_ptr<T>> tables;
};


template <typename T>
T* StatsTables<T>::get_table(const bcfio::Bcf* bid, uint32_t ctg_rid) {
    // If no table for contig has been allocate, create new table T
    // and store in table map
    if (tables.count(ctg_rid) == 0) {
        const char* ctg_name = bcf_hdr_id2name(bid->hdr, 
                ctg_rid);

        std::unique_ptr<T> res_ = T::init(ctg_name);
        if (res_ == nullptr)
            return nullptr;

        tables[ctg_rid] = std::move(res_);
    }
   
    // This value may be nullptr, need to check
    return tables[ctg_rid].get();
}

template <typename T>
Rcpp::List StatsTables<T>::to_r() const {
    Rcpp::String ctg_name;
    Rcpp::List out {};
    for (auto& [key, ptr] : tables) {
        ctg_name = ptr->contig_r_str();
        out[ctg_name] = ptr->to_r();
    }

    return out;
}


#endif
