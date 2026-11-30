#include "Rtatami.h"
#include "Rcpp.h"
#include "tatami/tatami.hpp"
#include "Rmath.h"

#include <memory>
#include <string>
#include <stdexcept>

//[[Rcpp::export(rng=false)]]
SEXP apply_delayed_associative_arithmetic(SEXP raw_input, Rcpp::NumericVector val, bool row, std::string op) {
    Rtatami::BoundNumericPointer input(raw_input);
    Rcpp::List protectorate(2);
    protectorate[0] = input->original;

    std::shared_ptr<tatami::DelayedUnaryIsometricOperationHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> > opptr;
    if (val.size() == 1) {
        protectorate[1] = R_NilValue;
        if (op == "+") {
            opptr.reset(new tatami::DelayedUnaryIsometricAddScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val[0]));
        } else if (op == "*") {
            opptr.reset(new tatami::DelayedUnaryIsometricMultiplyScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val[0]));
        } else {
            throw std::runtime_error("unknown associative arithmetic operation '" + op + "'");
        }

    } else {
        protectorate[1] = val;
        tatami::ArrayView<double> view(static_cast<const double*>(val.begin()), val.size());
        if (op == "+") {
            opptr.reset(new tatami::DelayedUnaryIsometricAddVectorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
        } else if (op == "*") {
            opptr.reset(new tatami::DelayedUnaryIsometricMultiplyVectorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
        } else {
            throw std::runtime_error("unknown associative arithmetic operation '" + op + "'");
        }
    }

    auto output = Rtatami::new_BoundNumericMatrix();
    output->ptr.reset(new tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(input->ptr, std::move(opptr)));
    output->original = protectorate; // propagate protection for all child objects by copying references.
    return output;
}

template<bool right_>
std::shared_ptr<tatami::DelayedUnaryIsometricOperationHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> > set_delayed_nonassociative_arithmetic_scalar(
    double val,
    const std::string& op
) {
    std::shared_ptr<tatami::DelayedUnaryIsometricOperationHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> > opptr;
    if (op == "-") {
        opptr.reset(new tatami::DelayedUnaryIsometricSubtractScalarHelper<right_, Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val));
    } else if (op == "/") {
        opptr.reset(new tatami::DelayedUnaryIsometricDivideScalarHelper<right_, Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val));
    } else if (op == "%/%") {
        opptr.reset(new tatami::DelayedUnaryIsometricIntegerDivideScalarHelper<right_, Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val));
    } else if (op == "^") {
        opptr.reset(new tatami::DelayedUnaryIsometricPowerScalarHelper<right_, Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val));
    } else if (op == "%%") {
        opptr.reset(new tatami::DelayedUnaryIsometricModuloScalarHelper<right_, Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val));
    } else {
        throw std::runtime_error("unknown non-associative arithmetic operation '" + op + "'");
    }
    return opptr;
}

template<bool right_>
std::shared_ptr<tatami::DelayedUnaryIsometricOperationHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> > set_delayed_nonassociative_arithmetic_vector(
    const Rcpp::NumericVector& val,
    const std::string& op,
    bool row
) {
    std::shared_ptr<tatami::DelayedUnaryIsometricOperationHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> > opptr;
    tatami::ArrayView<double> view(static_cast<const double*>(val.begin()), val.size());
    if (op == "-") {
        opptr.reset(new tatami::DelayedUnaryIsometricSubtractVectorHelper<right_, Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
    } else if (op == "/") {
        opptr.reset(new tatami::DelayedUnaryIsometricDivideVectorHelper<right_, Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
    } else if (op == "%/%") {
        opptr.reset(new tatami::DelayedUnaryIsometricIntegerDivideVectorHelper<right_, Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
    } else if (op == "^") {
        opptr.reset(new tatami::DelayedUnaryIsometricPowerVectorHelper<right_, Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
    } else if (op == "%%") {
        opptr.reset(new tatami::DelayedUnaryIsometricModuloVectorHelper<right_, Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
    } else {
        throw std::runtime_error("unknown non-associative arithmetic operation '" + op + "'");
    }
    return opptr;
}

//[[Rcpp::export(rng=false)]]
SEXP apply_delayed_nonassociative_arithmetic(SEXP raw_input, Rcpp::NumericVector val, bool right, bool row, std::string op) {
    Rtatami::BoundNumericPointer input(raw_input);
    Rcpp::List protectorate(2);
    protectorate[0] = input->original;

    std::shared_ptr<tatami::DelayedUnaryIsometricOperationHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> > opptr;
    if (val.size() == 1) {
        protectorate[1] = R_NilValue;
        if (right) {
            opptr = set_delayed_nonassociative_arithmetic_scalar<true>(val[0], op);
        } else {
            opptr = set_delayed_nonassociative_arithmetic_scalar<false>(val[0], op);
        }
    } else {
        protectorate[1] = val;        
        if (right) {
            opptr = set_delayed_nonassociative_arithmetic_vector<true>(val, op, row);
        } else {
            opptr = set_delayed_nonassociative_arithmetic_vector<false>(val, op, row);
        }
    }

    auto output = Rtatami::new_BoundNumericMatrix();
    output->ptr.reset(new tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(input->ptr, std::move(opptr)));
    output->original = protectorate; // propagate protection for all child objects by copying references.
    return output;
}

//[[Rcpp::export(rng=false)]]
SEXP apply_delayed_comparison(SEXP raw_input, Rcpp::NumericVector val, bool row, std::string op) {
    Rtatami::BoundNumericPointer input(raw_input);
    Rcpp::List protectorate(2);
    protectorate[0] = input->original;

    std::shared_ptr<tatami::DelayedUnaryIsometricOperationHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> > opptr;
    if (val.size() == 1) {
        protectorate[1] = R_NilValue;
        if (op == "==") {
            opptr.reset(new tatami::DelayedUnaryIsometricEqualScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val[0]));
        } else if (op == ">") {
            opptr.reset(new tatami::DelayedUnaryIsometricGreaterThanScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val[0]));
        } else if (op == "<") {
            opptr.reset(new tatami::DelayedUnaryIsometricLessThanScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val[0]));
        } else if (op == ">=") {
            opptr.reset(new tatami::DelayedUnaryIsometricGreaterThanOrEqualScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val[0]));
        } else if (op == "<=") {
            opptr.reset(new tatami::DelayedUnaryIsometricLessThanOrEqualScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val[0]));
        } else if (op == "!=") {
            opptr.reset(new tatami::DelayedUnaryIsometricNotEqualScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, double>(val[0]));
        } else {
            throw std::runtime_error("unknown delayed comparison operation '" + op + "'");
        }
    } else {
        protectorate[1] = val;
        tatami::ArrayView<double> view(static_cast<const double*>(val.begin()), val.size());
        if (op == "==") {
            opptr.reset(new tatami::DelayedUnaryIsometricEqualVectorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
        } else if (op == ">") {
            opptr.reset(new tatami::DelayedUnaryIsometricGreaterThanVectorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
        } else if (op == "<") {
            opptr.reset(new tatami::DelayedUnaryIsometricLessThanVectorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
        } else if (op == ">=") {
            opptr.reset(new tatami::DelayedUnaryIsometricGreaterThanOrEqualVectorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
        } else if (op == "<=") {
            opptr.reset(new tatami::DelayedUnaryIsometricLessThanOrEqualVectorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
        } else if (op == "!=") {
            opptr.reset(new tatami::DelayedUnaryIsometricNotEqualVectorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
        } else {
            throw std::runtime_error("unknown delayed comparison operation '" + op + "'");
        }
    }

    auto output = Rtatami::new_BoundNumericMatrix();
    output->ptr.reset(new tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(input->ptr, std::move(opptr)));
    output->original = protectorate; // propagate protection for all child objects by copying references.
    return output;
}

//[[Rcpp::export(rng=false)]]
SEXP apply_delayed_boolean(SEXP raw_input, Rcpp::LogicalVector val, bool row, std::string op) {
    Rtatami::BoundNumericPointer input(raw_input);
    Rcpp::List protectorate(2);
    protectorate[0] = input->original;

    std::shared_ptr<tatami::DelayedUnaryIsometricOperationHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> > opptr;
    if (val.size() == 1) {
        protectorate[1] = R_NilValue;
        if (op == "&") {
            opptr.reset(new tatami::DelayedUnaryIsometricBooleanAndScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>(val[0]));
        } else if (op == "|") {
            opptr.reset(new tatami::DelayedUnaryIsometricBooleanOrScalarHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>(val[0]));
        } else {
            throw std::runtime_error("unknown delayed boolean operation '" + op + "'");
        }
    } else {
        protectorate[1] = val;
        tatami::ArrayView<int> view(static_cast<const int*>(val.begin()), val.size());
        if (op == "&") {
            opptr.reset(new tatami::DelayedUnaryIsometricBooleanAndVectorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
        } else if (op == "|") {
            opptr.reset(new tatami::DelayedUnaryIsometricBooleanOrVectorHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index, decltype(view)>(std::move(view), row));
        } else {
            throw std::runtime_error("unknown delayed boolean operation '" + op + "'");
        }
    }

    auto output = Rtatami::new_BoundNumericMatrix();
    output->ptr.reset(new tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(input->ptr, std::move(opptr)));
    output->original = protectorate; // propagate protection for all child objects by copying references.
    return output;
}

//[[Rcpp::export(rng=false)]]
SEXP apply_delayed_boolean_not(SEXP raw_input) {
    Rtatami::BoundNumericPointer input(raw_input);
    auto output = Rtatami::new_BoundNumericMatrix();
    output->ptr.reset(
        new tatami::DelayedUnaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(
            input->ptr,
            std::make_shared<tatami::DelayedUnaryIsometricBooleanNotHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> >()
        )
    );
    output->original = input->original; // copying the reference to propagate GC protection.
    return output;
}
