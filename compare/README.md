# Comparing to UCLCHEM

Comparing the outputs of JUCLCHEM to the original UCLCHEM uses [PythonCall](https://juliapy.github.io/PythonCall.jl/stable/pythoncall/). 

1. Create an environment (using conda, uv, etc)
2. Install UCLCHEM in it
3. Start Julia using 
    ```bash
    JULIA_PYTHONCALL_EXE=$(which python3) julia --project
    ```
    in the `compare` directory. This tells PythonCall to use the current python environment (see [here](https://juliapy.github.io/PythonCall.jl/stable/pythoncall/#Special-exe-values)).
4. Run the comparison script:
    ```julia
    include("run.jl")
    ```

## Note:
Only `run_type="external"` models work because through PythonCall (because of the signal handling?, not entirely sure).
