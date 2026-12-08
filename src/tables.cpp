
#include <tables.h>


ContigFstatTable::~ContigFstatTable() {
    if (ctg_name_)
        delete[] ctg_name_;
}


ctg_fstat_tab_t ContigFstatTable::init(const char* contig) {

    if (contig == nullptr)
        return nullptr;

    // Copy C-string to newly allocated memory
    size_t contig_len = std::strlen(contig);
    char* contig_copy = new(std::nothrow) char[contig_len + 1];
    if (contig_copy == nullptr)
        return nullptr;
    std::memset(contig_copy, '\0', contig_len+1);
    std::strncpy(contig_copy, contig, contig_len);

    // Initialize vectors for storing data
    std::vector<int64_t> pos;
    pos.reserve(DEFAULT_TABLE_SIZE);

    std::vector<Fstat> records;
    records.reserve(DEFAULT_TABLE_SIZE);

    ContigFstatTable* ctable = new(std::nothrow) ContigFstatTable(contig_copy,
            std::move(pos),
            std::move(records));
    if (ctable == nullptr) {
        delete[] contig_copy;
        return nullptr;
    }
    return std::unique_ptr<ContigFstatTable>(ctable);
}


// Note: make a copy of fstat and then move into vector
void ContigFstatTable::update(const Fstat fstat) {
    records_.push_back(std::move(fstat));
}


Rcpp::NumericMatrix ContigFstatTable::to_r() const {
    Rcpp::CharacterVector cnames = Rcpp::CharacterVector::create("pos",
            "fstat",
            "df_num",
            "df_denom",
            "status",
            "pval");

    Rcpp::NumericMatrix out(records_.size(), cnames.size());
    Rcpp::colnames(out) = cnames;

    // TODO: warning for when floating point can't faithfully
    // represent integers, e.g. when they exceed a certain number
    // the gaps between success values will be bigger than 1
    const Fstat* rec;
    for (uint32_t i = 0; i < records_.size(); i++) {
        rec = &(records_[i]);
        out(i, 0) = static_cast<double>(pos_[i]);
        out(i, 1) = rec->fstat;
        out(i, 2) = static_cast<double>(rec->df_num);
        out(i, 3) = static_cast<double>(rec->df_denom);
        out(i, 4) = static_cast<double>(rec->status);
        out(i, 5) = rec->pval;
    }

    return out;
}


Rcpp::String ContigFstatTable::contig_r_str() const {
    return Rcpp::String(ctg_name_);
}
