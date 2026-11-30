#include "Rtatami.h"
#include "Rcpp.h"
#include "tatami/tatami.hpp"

#include <memory>
#include <string>
#include <stdexcept>

//[[Rcpp::export(rng=false)]]
SEXP apply_delayed_binary_operation(SEXP left_input, SEXP right_input, std::string op) {
    Rtatami::BoundNumericPointer left(left_input);
    Rtatami::BoundNumericPointer right(right_input);
    const auto& left_shared = left->ptr;
    const auto& right_shared = right->ptr;
    Rcpp::List protectorate(2);
    protectorate[0] = left->original;
    protectorate[1] = right->original;

    std::shared_ptr<tatami::DelayedBinaryIsometricOperationHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index> > opptr;
    if (op == "+") {
        opptr.reset(new tatami::DelayedBinaryIsometricAddHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "-") {
        opptr.reset(new tatami::DelayedBinaryIsometricSubtractHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "*") {
        opptr.reset(new tatami::DelayedBinaryIsometricMultiplyHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "/") {
        opptr.reset(new tatami::DelayedBinaryIsometricDivideHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "%/%") {
        opptr.reset(new tatami::DelayedBinaryIsometricIntegerDivideHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "^") {
        opptr.reset(new tatami::DelayedBinaryIsometricPowerHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "%%") {
        opptr.reset(new tatami::DelayedBinaryIsometricModuloHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "==") {
        opptr.reset(new tatami::DelayedBinaryIsometricEqualHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "!=") {
        opptr.reset(new tatami::DelayedBinaryIsometricNotEqualHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == ">") {
        opptr.reset(new tatami::DelayedBinaryIsometricGreaterThanHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "<") {
        opptr.reset(new tatami::DelayedBinaryIsometricLessThanHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == ">=") {
        opptr.reset(new tatami::DelayedBinaryIsometricGreaterThanOrEqualHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "<=") {
        opptr.reset(new tatami::DelayedBinaryIsometricLessThanOrEqualHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "&") {
        opptr.reset(new tatami::DelayedBinaryIsometricBooleanAndHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else if (op == "|") {
        opptr.reset(new tatami::DelayedBinaryIsometricBooleanOrHelper<Rtatami::Value, Rtatami::Value, Rtatami::Index>);
    } else {
        throw std::runtime_error("unknown delayed binary operation '" + op + "'");
    }

    auto output = Rtatami::new_BoundNumericMatrix();
    output->ptr.reset(new tatami::DelayedBinaryIsometricOperation<Rtatami::Value, Rtatami::Value, Rtatami::Index>(left_shared, right_shared, std::move(opptr)));
    output->original = protectorate; // propagate protection for all child objects by copying references.
    return output;
}
