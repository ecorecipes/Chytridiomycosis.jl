using Documenter
using Chytridiomycosis

makedocs(;
    modules = [Chytridiomycosis],
    authors = "Simon Frost",
    sitename = "Chytridiomycosis.jl",
    checkdocs = :exports,
    warnonly = false,
    format = Documenter.HTML(;
        prettyurls = get(ENV, "CI", "false") == "true",
        canonical = "https://ecorecipes.github.io/Chytridiomycosis.jl",
        size_threshold = 2^21,
        # the tutorials carry equations and SVG figures inline
        size_threshold_warn = 2^18
    ),
    pages = [
        "Home" => "index.md",
        "Tutorials" => [
            "Published models" => [
                "Can a Bsal outbreak be stopped?" => "tutorials/01_bsal.md",
                "Does it matter that frogs carry different loads?" => "tutorials/02_load_ipm.md",
                "Does chance decide whether frogs survive?" => "tutorials/03_stochastic.md",
                "Where does Bd live between hosts?" => "tutorials/04_environment.md",
                "What do field data say about Bd?" => "tutorials/05_field_data.md",
                "Thresholds and resilience" => "tutorials/06_resilience.md",
            ],
            "Modified and new models" => [
                "Does a protective microbiome save the population?" => "tutorials/07_building_realism.md",
                "One model, many switches" => "tutorials/08_nested_model.md",
                "Fitting to a field trial" => "tutorials/09_knapp_fit.md",
                "Frogs that carry different amounts of a protective bacterium" => "tutorials/10_bacteria_ipm.md",
                "Which response to a Bd outbreak, with new actions?" => "tutorials/11_decision_adapter.md",
            ],
        ],
        "Published models" => [
            "Bsal in fire salamanders (Schmidt 2017)" => "api/schmidt2017.md",
            "Bd loads in frogs (Briggs 2010)" => "api/briggs2010.md",
            "Common toads at a pond (Mitchell 2008)" => "api/mitchell2008.md",
            "Several hosts, one pool (Daversa 2022)" => "api/daversa2022.md",
            "Zoospore persistence (Rumschlag 2022)" => "api/rumschlag2022.md",
            "Adaptive immunity and treatments (Woodhams 2011)" => "api/woodhams2011.md",
            "Atelopus load and zoospore output (DiRenzo 2014)" => "api/direnzo2014.md",
            "Midwife toads and a zoospore pool (Doddington 2013)" => "api/doddington2013.md",
            "Overlapping habitats and dilution (Espira 2022)" => "api/espira2022.md",
            "Bd growth in varying temperatures (Gajewski 2021)" => "api/gajewski2021.md",
            "Thermal performance of Bd isolates (Sheets 2021)" => "api/sheets2021.md",
            "Refugia CTMC (Miller 2025)" => "api/miller2025.md",
            "Seasonal Bsal (Bozzuto 2019)" => "api/bozzuto2019.md",
            "Bsal transmission functions" => "api/bsal_transmission.md",
            "Stochastic IBM (Drawert 2017)" => "api/drawert2017.md",
            "Imperfect prophylaxis ABM (Barnett 2026)" => "api/barnett2026.md",
            "Life stages and temperature (Chowdhury 2025)" => "api/chowdhury2025.md",
            "Integral projection models (Wilber 2016)" => "api/wilber2016.md",
            "Extinction risk with a zoospore pool (Wilber 2017)" => "api/wilber2017.md",
            "Management decisions with an IPM (Canessa 2018)" => "api/canessa2018.md",
            "Load distributions and extinction risk (Louca 2014)" => "api/louca2014.md",
            "Outbreak-state HMM (Wilber 2022)" => "api/wilber2022.md",
            "Occupancy models (Mosher 2018, Adams 2010)" => "api/occupancy.md",
            "Pradel recruitment and growth (Hardy 2023)" => "api/hardy2023.md",
            "Treatment and population projection (Cook 2022)" => "api/cook2022.md",
            "Age truncation and metapopulations (Heard 2024)" => "api/heard2024.md",
            "Watering timing and extinction (Turner 2025)" => "api/turner2025.md",
            "Multistate CMR and POPAN (Brannelly 2018)" => "api/brannelly2018.md",
            "Hurdle model across species (Grear 2025)" => "api/grear2025.md",
            "Multistate survival (Hollanders 2023, Palomar 2023)" => "api/multistate.md",
        ],
        "Modified models" => [
            "Load models" => "api/load.md",
            "Life stages" => "api/stages.md",
            "Fitting to field data" => "api/fitting.md",
            "Bayesian fit to field data" => "api/knapp_bayes.md",
        ],
        "New models" => [
            "Microbiome treatment" => "api/treatment.md",
            "Two-trait IPM: Bd and bacteria" => "api/bacteria_ipm.md",
            "Nested and stochastic models" => "api/nested.md",
            "Swabs, eDNA and identifiability" => "api/identifiability.md",
        ],
        "Infrastructure" => [
            "Parameter compendium" => "api/compendium.md",
            "Units and loads" => "api/units.md",
            "Thermal performance" => "api/thermal.md",
            "Swab loads: units, likelihoods, operators" => "api/observation_load.md",
            "Validation targets" => "api/validation.md",
            "Solving problems" => "api/solving.md",
            "Resilience and thresholds" => "api/resilience.md",
        ],
    ]
)

if get(ENV, "CI", "false") == "true"
    deploydocs(; repo = "github.com/ecorecipes/Chytridiomycosis.jl.git", push_preview = true)
end
