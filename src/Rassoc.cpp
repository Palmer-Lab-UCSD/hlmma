
#include <Rassoc.h>


// [[Rcpp::export]]
Rcpp::List stream_ctg_assoc_(bconn_t bconn, 
        const char* format_id,
        const Rcpp::NumericVector& phenotypes,
        const Rcpp::NumericMatrix& covariates,
        const Rcpp::NumericMatrix& grm,
        const Rcpp::List& var_components,
        const double row_sum) {

    if (!bcfio::is_open(bconn.get()))
        Rcpp::stop(status_msg(Status::ErrBcfNotOpen));

    if (format_id == nullptr)
        Rcpp::stop(status_msg(Status::ErrInvalidInput));

    // Eigen decompose the phenotype covariance matrix under the model
    const mapmat_t grm_mat = Rcpp::as<mapmat_t>(grm);

    idx_t nsamps = grm_mat.rows();
    symm_eigen_t eig_decomp(nsamps);
    eig_decomp.compute(grm_mat);
    if (eig_decomp.info() != Eigen::Success)
        Rcpp::stop("Eigendecomposition of grm failed.");

    double delta = var_components["delta"];

    const vecd_t& grm_eig_vals = eig_decomp.eigenvalues();
    matd_t eigval_inv_matrix = Eigen::MatrixXd::Zero(nsamps, nsamps);

    // TODO: Make more robust for when delta is zero, or Inf.
    double model_eig_val = 0;
    for (int i = 0; i < nsamps; i++) {
        model_eig_val = grm_eig_vals[i] + delta;

        if (model_eig_val < 0)
            Rcpp::stop("Model covariances produces negative variances");

        if (model_eig_val == 0)
            Rcpp::stop("Model covariance is not full rank.");

        eigval_inv_matrix(i, i) = 1 / std::sqrt(model_eig_val);
    }


    matd_t eig_transform = eigval_inv_matrix * eig_decomp.eigenvectors().transpose();

    const mapvec_t y = Rcpp::as<mapvec_t>(phenotypes);
    const mapmat_t covars = Rcpp::as<mapmat_t>(covariates);

    // Determine the type data are stored in the bcf stream
    bcfio::BcfHdrAttr hattr {};
    Status status = bcfio::decode_hts_idinfo(bconn->hdr,
            format_id,
            BCF_HL_FMT,
            &hattr);
    if (status != Status::Success)
        Rcpp::stop(status_msg(status));

    switch (hattr.type) {
    case BCF_HT_REAL:
        return run_stream_ctg_assoc_<float>(bconn.get(),
            format_id,
            y, 
            covars, 
            eig_transform,
            select_func_gmat_update<float>(row_sum));
    case BCF_HT_INT:
        Rcpp::stop("Not implemented error");
    }

    Rcpp::stop("Unsupported Bcf Type"); 
}

