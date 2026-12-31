! Full Suite interface. Counterfactual comparisons are independent of the allocator.
module memory_budget
    use memory_arithmetic
    use memory_comparison, only: budget_comparison, compare_budget
    implicit none (type, external)
    public
end module memory_budget
