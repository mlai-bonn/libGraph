//
// Created by Florian on 12.04.2021.
//

#ifndef CLOSURES_BASEOPERATOR_H
#define CLOSURES_BASEOPERATOR_H

#include <iostream>
#include <limits>
#include <map>
#include <set>
#include <string>
#include <utility>
#include <vector>
#include "../io/StaticFunctions.h"

/**
 * @brief The data members of ClosureParameters, as a plain aggregate.
 * @details ClosureParameters is polymorphic (it has a virtual destructor, so that a closure operator can check the
 * concrete parameter type with dynamic_cast), and a polymorphic class cannot be designated-initialised. This
 * aggregate keeps the idiom working: `GraphClosureParameters({.input_set = {0, 1}, .theta = 5})`.
 *
 * Inputs (never modified by a closure call):
 * - input_set: the set to close
 * - element_to_add: if set (not NO_ELEMENT), the closure of input_set + {element_to_add} is computed, assuming that
 *   input_set is already closed (the search then starts from element_to_add only)
 * - theta, onlyPreClosure, iteration_number, timeConstraint, analyze_pre_closure_depth: search options
 * - forbidden_elements: optional; output_intersects_forbidden reports whether the closure meets this set
 *
 * Outputs (reset by every closure call):
 * - closed_set: the closure
 * - added_elements: closed_set minus input_set (contains element_to_add unless it was in input_set)
 * - output_is_all: the closure contains every node
 * - output_intersects_forbidden, maximum_pre_closure_depth, pre_closure_depth
 */
struct ClosureParametersData {
    std::set<NodeId> input_set  = std::set<NodeId>();
    int theta = std::numeric_limits<int>::max();
    bool output_is_all = false;
    bool output_intersects_forbidden = false;
    NodeId element_to_add = static_cast<NodeId>(-1);
    bool onlyPreClosure = false;
    int incrementalCount = -1;
    double timeConstraint = -1;
    double lower_bound = 0.75;
    int iteration_number = 0;
    int target_set_size = 0;
    int maximum_pre_closure_depth = 0;
    bool detailed_analysis = false;
    bool analyze_pre_closure_depth = false;
    std::map<int, std::vector<NodeId>> pre_closure_depth{};

    std::set<NodeId> closed_set = std::set<NodeId>();
    std::set<NodeId> added_elements = std::set<NodeId>();
    const std::set<NodeId>* forbidden_elements = nullptr;
};

struct ClosureParameters : ClosureParametersData {
public:
    // value of element_to_add that means "no element"
    static constexpr NodeId NO_ELEMENT = static_cast<NodeId>(-1);

    ClosureParameters() = default;
    // implicit on purpose: allows ClosureParameters({.input_set = {...}})
    ClosureParameters(ClosureParametersData data) : ClosureParametersData(std::move(data)) {}
    ClosureParameters(const ClosureParameters&) = default;
    ClosureParameters(ClosureParameters&&) noexcept = default;
    ClosureParameters& operator=(const ClosureParameters&) = default;
    ClosureParameters& operator=(ClosureParameters&&) noexcept = default;
    virtual ~ClosureParameters() = default;

    void print()
    {
        std::cout << "Size: " << closed_set.size() << std::endl;
        std::cout << "Input Set: " << StaticFunctionsLib::print<std::set<NodeId>, NodeId>(this->input_set) << std::endl;
        std::cout << "Closed Set: " << StaticFunctionsLib::print<std::set<NodeId>, NodeId>(this->closed_set) << std::endl;
        std::cout << "Added Elements: " << StaticFunctionsLib::print<std::set<NodeId>, NodeId>(this->added_elements) << std::endl;
    };
    void reset()
    {
        this->output_intersects_forbidden = false;
        this->output_is_all = false;
        lower_bound = 0.75;
        target_set_size = 0;
        maximum_pre_closure_depth = 0;
    };


    void clear(){
        this->output_intersects_forbidden = false;
        this->output_is_all = false;
        this->onlyPreClosure = false;
        this->incrementalCount = -1;
        this->timeConstraint = -1;
        this->element_to_add = NO_ELEMENT;
        this->closed_set.clear();
        this->added_elements.clear();
        this->pre_closure_depth.clear();
        lower_bound = 0.75;
        target_set_size = 0;
        iteration_number = 0;
    };
};

template <typename T>
class BaseOperator {
public:
    explicit BaseOperator(std::string name) : _name(std::move(name)){}

    BaseOperator() = default;
    BaseOperator(const BaseOperator&) = default;
    BaseOperator(BaseOperator&&) noexcept = default;
    BaseOperator& operator=(const BaseOperator&) = default;
    BaseOperator& operator=(BaseOperator&&) noexcept = default;
    virtual ~BaseOperator() = default;

    std::string getName(){return _name;};

    virtual void closure(ClosureParameters& ClosureOutput) = 0;

private:
    std::string _name;

};

#endif //CLOSURES_BASEOPERATOR_H
