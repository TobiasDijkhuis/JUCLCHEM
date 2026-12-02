using JUCLCHEM:
    read_species_file,
    read_reaction_file,
    create_reaction_system,
    create_odeproblem,
    PhysicsState,
    SECONDS_PER_YEAR,
    get_pmap,
    simulate
using PythonCall: pyimport, pyconvert
using OrdinaryDiffEq
using Plots
using Catalyst: species

uclchem = pyimport("uclchem")

network_dir = string(uclchem.utils.UCLCHEM_ROOT_DIR)

@assert isdir(
    network_dir,
) "Directory that should contain network '$(network_dir)' does not exist."
species_path = joinpath(network_dir, "species.csv")
reactions_path = joinpath(network_dir, "reactions.csv")
species_list = read_species_file(species_path)
reactions_list = read_reaction_file(reactions_path)

system = create_reaction_system(species_list, reactions_list)
physics_state = PhysicsState(
    n_H = 1.0e4,
    T_gas = 10,
    T_dust = 10,
    A_V = 1,
    ζ = 1,
    radfield = 1,
)
pmap = get_pmap(system, ps = physics_state)
odeproblem = create_odeproblem(system; pmap = pmap, tspan = (0, 1.0e6 * SECONDS_PER_YEAR))
sol = simulate(odeproblem)

model = uclchem.model.Cloud(
    param_dict = Dict(
        "initialDens" => 1.0e4,
        "initialTemp" => 10,
        "baseAv" => 0,
        "radfield" => 1,
        "zeta" => 1,
        "finalTime" => 1.0e6,
    ),
    run_type = "external",
)
model.run()
physics, abundances = model.get_dataframes(joined = false)

species_plot = ["H2", "CO"]
n = length(species_plot)
colors = palette(:default)[1:n]'

p = plot(
    sol,
    idxs = [Symbol(spec) for spec in species_plot],
    xscale = :log10,
    yscale = :log10,
    denseplot = false,
    ylims = [1.0e-30, 1.0e0],
    xlims = [1.0e0 * SECONDS_PER_YEAR, 1.0e6 * SECONDS_PER_YEAR],
    color = colors,
    xlabel = "Time (seconds)",
    ylabel = "Abundance (wrt H)",
)

for (idx, spec) in enumerate(species_plot)
    plot!(
        pyconvert(Vector, physics["Time"].to_numpy()) * SECONDS_PER_YEAR,
        pyconvert(Vector, abundances[spec].to_numpy()),
        color = colors[idx],
        line = :dash,
        label = :none,
    )
end
display(p)

for spec in species(system)
    juclchem_abund = sol(1.0e6 * SECONDS_PER_YEAR, idxs = spec)
    uclchem_abund = abundances[string[spec]].iloc[-1]
    ratio = juclchem_abund / uclchem_abund
    println(spec, juclchem_abund, uclchem_abund, ratio)
end
