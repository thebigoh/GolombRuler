#=
Compute G_{-}(γ, k): the smallest N such that there exists a set 
A[1]=0 < A[2] < ... < A[k]=N where no positive difference A[i]-A[j] 
(for 1 ≤ j < i ≤ k) appears more than γ times.

Optimized with:
- DFS with branch-and-bound pruning
- Parallel search over prefixes
- Caching of results to JSON file
=#

using JSON
using Base.Threads

const CACHE_FILE = "g_minus_cache.json"

# Global cache: Dict mapping "γ,k" => Dict("N" => value, "witnesses" => [[...], ...])
const CACHE = Dict{String, Any}()
const CACHE_LOCK = ReentrantLock()

"""
Load cache from file if it exists.
"""
function load_cache!()
    lock(CACHE_LOCK) do
        if isfile(CACHE_FILE)
            try
                data = JSON.parsefile(CACHE_FILE)
                for (k, v) in data
                    CACHE[k] = v
                end
                println("Loaded $(length(CACHE)) cached values from $CACHE_FILE")
            catch e
                println("Warning: Could not load cache file: $e")
            end
        else
            println("No cache file found, starting fresh.")
        end
    end
end

"""
Save cache to file.
"""
function save_cache()
    lock(CACHE_LOCK) do
        open(CACHE_FILE, "w") do f
            JSON.print(f, CACHE, 2)
        end
    end
end

"""
Get cached result for (γ, k), or nothing if not cached.
"""
function get_cached(γ::Int, k::Int)
    key = "$γ,$k"
    lock(CACHE_LOCK) do
        if haskey(CACHE, key)
            entry = CACHE[key]
            return entry["N"], [Vector{Int}(w) for w in entry["witnesses"]]
        end
        return nothing
    end
end

"""
Store result in cache.
"""
function set_cached(γ::Int, k::Int, N::Int, witnesses::Vector{Vector{Int}})
    key = "$γ,$k"
    lock(CACHE_LOCK) do
        CACHE[key] = Dict("N" => N, "witnesses" => witnesses)
    end
    save_cache()
end

"""
Check if adding element `val` to partial set `A` (with existing differences in `diff_count`)
would violate the γ constraint. Returns the new differences if valid, or nothing if invalid.
"""
function try_add_element(A::Vector{Int}, val::Int, diff_count::Dict{Int,Int}, γ::Int)
    new_diffs = Dict{Int,Int}()
    for a in A
        d = val - a
        current = get(diff_count, d, 0) + get(new_diffs, d, 0)
        if current + 1 > γ
            return nothing
        end
        new_diffs[d] = get(new_diffs, d, 0) + 1
    end
    return new_diffs
end

"""
Merge new differences into existing diff_count.
"""
function merge_diffs!(diff_count::Dict{Int,Int}, new_diffs::Dict{Int,Int})
    for (d, c) in new_diffs
        diff_count[d] = get(diff_count, d, 0) + c
    end
end

"""
Greedy algorithm to find an upper bound for G₋(γ, k).
Always picks the smallest valid next element.
"""
function greedy_upper_bound(γ::Int, k::Int)
    if k == 1
        return 0, [0]
    end
    
    A = [0]
    diff_count = Dict{Int,Int}()
    
    for i in 2:k
        # Find smallest valid next element
        val = A[end] + 1
        while true
            new_diffs = try_add_element(A, val, diff_count, γ)
            if new_diffs !== nothing
                push!(A, val)
                merge_diffs!(diff_count, new_diffs)
                break
            end
            val += 1
            if val > 10000  # Safety limit
                error("Greedy algorithm failed to find valid element")
            end
        end
    end
    
    return A[end], A
end

"""
Extend an existing witness by one element, greedily.
Used to get a tighter upper bound by extending optimal (k-1)-witness.
"""
function extend_witness_greedily(witness::Vector{Int}, γ::Int)
    A = copy(witness)
    
    # Rebuild the diff_count from the witness
    diff_count = Dict{Int,Int}()
    for i in 2:length(A)
        for j in 1:i-1
            d = A[i] - A[j]
            diff_count[d] = get(diff_count, d, 0) + 1
        end
    end
    
    # Find smallest valid next element
    val = A[end] + 1
    while true
        new_diffs = try_add_element(A, val, diff_count, γ)
        if new_diffs !== nothing
            push!(A, val)
            return A[end], A
        end
        val += 1
        if val > 10000  # Safety limit
            error("Failed to extend witness")
        end
    end
end

"""
Mutable container for shared search state, protected by a lock.
"""
mutable struct SharedState
    best_N::Int
    best_witnesses::Vector{Vector{Int}}
    lock::ReentrantLock
end

function SharedState(initial_N::Int, initial_witness::Vector{Int})
    SharedState(initial_N, [copy(initial_witness)], ReentrantLock())
end

"""
Try to update shared state with a new solution.
"""
function try_update!(state::SharedState, N::Int, witness::Vector{Int})
    # Validate inputs before taking the lock
    if length(witness) == 0 || witness[end] != N
        @warn "Invalid witness: N=$N, witness=$witness"
        return
    end
    
    lock(state.lock) do
        if N < state.best_N
            state.best_N = N
            empty!(state.best_witnesses)
            push!(state.best_witnesses, copy(witness))
        elseif N == state.best_N
            push!(state.best_witnesses, copy(witness))
        end
    end
end

"""
Get current best_N (thread-safe read).
"""
function get_best_N(state::SharedState)::Int
    lock(state.lock) do
        return state.best_N
    end
end

"""
DFS to find all optimal sets, starting from a partial set.
Updates shared state as it finds solutions.

Parameters:
- A: current partial set
- diff_count: differences already used
- γ: max multiplicity
- k: target size
- G_lookup: precomputed G₋(γ, j) for j < k
- state: shared state containing best_N and best_witnesses
- use_reflection_symmetry: if true, only accept solutions where A[2] + A[k-1] ≤ A[k]
"""
function dfs!(
    A::Vector{Int},
    diff_count::Dict{Int,Int},
    γ::Int,
    k::Int,
    G_lookup::Vector{Int},
    state::SharedState,
    use_reflection_symmetry::Bool
)
    current_len = length(A)
    
    if current_len == k
        # Found a complete set - validate before accepting
        N = A[end]
        if A[1] != 0
            @warn "Invalid solution: A[1] != 0, A = $A"
            return
        end
        if !issorted(A) || length(unique(A)) != k
            @warn "Invalid solution: not strictly increasing, A = $A"
            return
        end
        
        # Reflection symmetry check: only accept if A[2] + A[k-1] ≤ A[k]
        # This ensures we get one representative from each reflection pair.
        # The reflection of [0, a₂, ..., a_{k-1}, N] is [0, N-a_{k-1}, ..., N-a₂, N]
        # We prefer the one where a₂ ≤ N - a_{k-1}, i.e., a₂ + a_{k-1} ≤ N
        if use_reflection_symmetry && k >= 3
            if A[2] + A[end-1] > A[end]
                return  # Skip this solution, its reflection will be found
            end
        end
        
        try_update!(state, N, A)
        return
    end
    
    # Pruning bound: A[i] ≤ best_N - G₋(γ, k-i+1)
    # Here i = current_len + 1 (1-indexed position we're filling)
    # So we need G₋(γ, k - (current_len + 1) + 1) = G₋(γ, k - current_len)
    remaining = k - current_len
    g_remaining = remaining > 0 ? G_lookup[remaining] : 0
    
    max_val = get_best_N(state) - g_remaining
    min_val = A[end] + 1
    
    if min_val > max_val
        return  # Prune this branch
    end
    
    # Try each valid next value
    for val in min_val:max_val
        # Check if best_N changed and we should prune
        if val > get_best_N(state) - g_remaining
            break
        end
        
        new_diffs = try_add_element(A, val, diff_count, γ)
        if new_diffs !== nothing
            # Recurse
            push!(A, val)
            merge_diffs!(diff_count, new_diffs)
            
            dfs!(A, diff_count, γ, k, G_lookup, state, use_reflection_symmetry)
            
            # Backtrack
            pop!(A)
            for (d, c) in new_diffs
                diff_count[d] -= c
                if diff_count[d] == 0
                    delete!(diff_count, d)
                end
            end
        end
    end
end

"""
Process a single prefix in the DFS. Designed to be called from a thread.
"""
function process_prefix(
    A_prefix::Vector{Int},
    diff_prefix::Dict{Int,Int},
    γ::Int,
    k::Int,
    G_lookup::Vector{Int},
    state::SharedState,
    use_reflection_symmetry::Bool
)
    # Create thread-local copies
    A = copy(A_prefix)
    diff_count = copy(diff_prefix)
    dfs!(A, diff_count, γ, k, G_lookup, state, use_reflection_symmetry)
end

"""
Generate all valid prefixes of length `prefix_len` for the search.
"""
function generate_prefixes(
    γ::Int,
    k::Int,
    prefix_len::Int,
    G_lookup::Vector{Int},
    best_N::Int
)
    prefixes = Vector{Tuple{Vector{Int}, Dict{Int,Int}}}()
    
    function gen_dfs!(A::Vector{Int}, diff_count::Dict{Int,Int})
        if length(A) == prefix_len
            push!(prefixes, (copy(A), copy(diff_count)))
            return
        end
        
        current_len = length(A)
        remaining = k - current_len
        g_remaining = remaining > 0 ? G_lookup[remaining] : 0
        max_val = best_N - g_remaining
        min_val = A[end] + 1
        
        for val in min_val:max_val
            new_diffs = try_add_element(A, val, diff_count, γ)
            if new_diffs !== nothing
                push!(A, val)
                merge_diffs!(diff_count, new_diffs)
                
                gen_dfs!(A, diff_count)
                
                pop!(A)
                for (d, c) in new_diffs
                    diff_count[d] -= c
                    if diff_count[d] == 0
                        delete!(diff_count, d)
                    end
                end
            end
        end
    end
    
    gen_dfs!([0], Dict{Int,Int}())
    return prefixes
end

"""
Compute G₋(γ, k) using parallel DFS with pruning.
Returns (N, witnesses) where witnesses is a list of all optimal sets.
"""
function G_minus(γ::Int, k::Int)
    # Check cache first
    cached = get_cached(γ, k)
    if cached !== nothing
        println("  Using cached value for G₋($γ, $k)")
        return cached
    end
    
    # Base case: if k ≤ γ+1, then G₋(γ,k) = k-1 with witness [0,1,...,k-1]
    # This works because the set [0,1,...,k-1] has differences 1,2,...,k-1
    # where difference d appears (k-d) times. Max is (k-1) times for d=1.
    # If k-1 ≤ γ, this is valid.
    if k <= γ + 1
        witness = collect(0:k-1)
        set_cached(γ, k, k-1, [witness])
        return k-1, [witness]
    end
    
    # Ensure we have G₋(γ, j) for all j < k (for pruning bounds)
    G_lookup = Vector{Int}(undef, k)
    for j in 1:k-1
        if j <= γ + 1
            G_lookup[j] = j - 1
        else
            result = get_cached(γ, j)
            if result === nothing
                N, _ = G_minus(γ, j)
                G_lookup[j] = N
            else
                G_lookup[j] = result[1]
            end
        end
    end
    
    # Get initial upper bound
    # For k > γ+5, extend a witness for k-1 greedily (tighter bound)
    # Otherwise, use fully greedy construction
    if k > γ + 5
        # Get a witness for k-1
        prev_result = get_cached(γ, k-1)
        if prev_result !== nothing
            _, prev_witnesses = prev_result
            prev_witness = prev_witnesses[1]
            # Extend it greedily
            greedy_N, greedy_witness = extend_witness_greedily(prev_witness, γ)
            println("  Extended k-1 witness to get bound for G₋($γ, $k): $greedy_N with $greedy_witness")
        else
            greedy_N, greedy_witness = greedy_upper_bound(γ, k)
            println("  Greedy bound for G₋($γ, $k): $greedy_N with $greedy_witness")
        end
    else
        greedy_N, greedy_witness = greedy_upper_bound(γ, k)
        println("  Greedy bound for G₋($γ, $k): $greedy_N with $greedy_witness")
    end
    
    # Determine whether to use threads and reflection optimization
    use_threads = k > γ + 5
    use_reflection_symmetry = k > γ + 5
    
    # If using reflection symmetry, ensure greedy witness satisfies the condition
    # or replace it with its reflection
    if use_reflection_symmetry && k >= 3
        if greedy_witness[2] + greedy_witness[end-1] > greedy_witness[end]
            # Use the reflection instead
            N = greedy_witness[end]
            greedy_witness = vcat([0], [N - greedy_witness[end-i] for i in 1:k-2], [N])
        end
    end
    
    # Initialize shared state
    state = SharedState(greedy_N, greedy_witness)
    
    if !use_threads
        # Single-threaded DFS for small k
        println("  Running single-threaded search...")
        A = [0]
        diff_count = Dict{Int,Int}()
        dfs!(A, diff_count, γ, k, G_lookup, state, use_reflection_symmetry)
    else
        # Determine prefix length
        prefix_len = max(2, ceil(Int, k / 3))
        
        # Generate prefixes
        println("  Generating prefixes of length $prefix_len...")
        prefixes = generate_prefixes(γ, k, prefix_len, G_lookup, greedy_N)
        println("  Generated $(length(prefixes)) prefixes")
        
        if length(prefixes) == 0
            # Greedy solution is optimal
            final_N = state.best_N
            final_witnesses = state.best_witnesses
            set_cached(γ, k, final_N, final_witnesses)
            return final_N, final_witnesses
        end
        
        # Parallel DFS over prefixes
        n_threads = nthreads()
        println("  Running parallel search with $n_threads threads over $(length(prefixes)) prefixes...")
        println("  Using reflection symmetry optimization (witnesses up to reflection)")
        
        @threads for idx in eachindex(prefixes)
            A_prefix, diff_prefix = prefixes[idx]
            process_prefix(A_prefix, diff_prefix, γ, k, G_lookup, state, use_reflection_symmetry)
        end
    end
    
    # Get final results (thread-safe)
    final_N, final_witnesses = lock(state.lock) do
        # Filter witnesses to only include those achieving best_N
        valid_witnesses = filter(w -> length(w) == k && w[end] == state.best_N, state.best_witnesses)
        (state.best_N, valid_witnesses)
    end
    
    # Remove duplicates
    unique_witnesses = unique(final_witnesses)
    
    # Sanity check: we should always have at least the greedy witness
    if isempty(unique_witnesses)
        @warn "No valid witnesses found! Using greedy solution."
        println("  DEBUG: state.best_N = $(state.best_N)")
        println("  DEBUG: state.best_witnesses = $(state.best_witnesses)")
        final_N = greedy_N
        unique_witnesses = [greedy_witness]
    end
    
    println("  Found G₋($γ, $k) = $final_N with $(length(unique_witnesses)) witness(es)")
    
    # Cache and return
    set_cached(γ, k, final_N, unique_witnesses)
    return final_N, unique_witnesses
end

"""
Main function: compute G₋(γ, k) for k = 1 to max_k.
"""
function main(γ::Int=2, max_k::Int=12)
    load_cache!()
    
    println("\nComputing G₋($γ, k) for k = 1 to $max_k")
    println("Using $(nthreads()) threads")
    println("="^70)
    
    results = Vector{Tuple{Int, Int, Vector{Vector{Int}}}}()
    
    for k in 1:max_k
        println("\nComputing G₋($γ, $k)...")
        t = @elapsed begin
            N, witnesses = G_minus(γ, k)
        end
        println("  Time: $(round(t, digits=2))s")
        
        push!(results, (k, N, witnesses))
    end
    
    # Summary table
    println("\n" * "="^70)
    println("SUMMARY TABLE")
    println("="^70)
    println("| k  | G₋($γ,k) | Witness Set A")
    println("|----|---------|--------------------------------------")
    for (k, N, witnesses) in results
        println("| $(lpad(k, 2)) | $(lpad(N, 3))     | $(witnesses[1])")
        for w in witnesses[2:end]
            println("|    |         | $w")
        end
    end
    
    return results
end

# Run if executed as script
if abspath(PROGRAM_FILE) == @__FILE__
    # Parse command line arguments
    γ = length(ARGS) >= 1 ? parse(Int, ARGS[1]) : 2
    max_k = length(ARGS) >= 2 ? parse(Int, ARGS[2]) : 12
    main(γ, max_k)
end
