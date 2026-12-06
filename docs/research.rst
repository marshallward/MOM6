Research using MOM6
====================

MOM6 is used for global ocean simulation, regional marine applications,
and idealized studies of ocean dynamics. These selected peer-reviewed
papers illustrate that range, including work developing and evaluating
MOM6-based configurations and parameterizations.

This is a starter list, not a comprehensive publication record or a list
of every paper citing MOM6. Entries were checked against publisher pages,
institutional publication records, or author-hosted papers on
6 December 2026. Each description identifies how the work uses MOM6.

Global ocean and sea ice
-------------------------

**Adcroft et al. (2019).**
`The GFDL Global Ocean and Sea Ice Model OM4.0: Model Description and
Simulation Features <https://doi.org/10.1029/2019MS001726>`_.
*Journal of Advances in Modeling Earth Systems*, 11, 3167--3211.

   **Model description and evaluation.** Describes OM4.0, combining MOM6
   with the SIS2 sea-ice model. Compares nominal half-degree and
   quarter-degree configurations and investigates vertical coordinates,
   mesoscale parameterization, water-mass structure, and model drift.
   A useful starting reference for global MOM6 configurations.

   `Institutional record and abstract
   <https://collaborate.princeton.edu/en/publications/the-gfdl-global-ocean-and-sea-ice-model-om40-model-description-an/>`_.

Regional oceans and marine ecosystems
--------------------------------------

**Drenkard et al. (2025).**
`A regional physical–biogeochemical ocean model for marine resource
applications in the Northeast Pacific (MOM6-COBALT-NEP10k v1.0)
<https://doi.org/10.5194/gmd-18-5245-2025>`_.
*Geoscientific Model Development*, 18, 5245--5290.

   **Regional model evaluation.** Uses a 10 km MOM6 configuration coupled
   to sea ice and biogeochemistry, extending from the Chukchi Sea to Baja
   California. Evaluates a multidecadal hindcast against physical,
   biogeochemical, and ecosystem indicators across the Northeast Pacific.

**Koul et al. (2024).**
`A Predicted Pause in the Rapid Warming of the Northwest Atlantic Shelf
in the Coming Decade <https://doi.org/10.1029/2024GL110946>`_.
*Geophysical Research Letters*, 51, e2024GL110946.

   **Prediction application.** Uses regional MOM6 to dynamically downscale
   global predictions and investigate decadal temperature changes on the
   Northwest Atlantic shelf. An example of applying a regional
   configuration to a scientific prediction question.

   `GFDL research summary
   <https://www.gfdl.noaa.gov/research_highlight/a-predicted-pause-in-the-rapid-warming-of-the-northwest-atlantic-shelf-in-the-coming-decade/>`_.

**Ross et al. (2023).**
`A high-resolution physical–biogeochemical model for marine resource
applications in the northwest Atlantic (MOM6-COBALT-NWA12 v1.0)
<https://doi.org/10.5194/gmd-16-6943-2023>`_.
*Geoscientific Model Development*, 16, 6943--6985.

   **Regional model development and evaluation.** Develops a
   one-twelfth-degree MOM6 configuration coupled to COBALT biogeochemistry
   and SIS2 sea ice. Evaluates basin-wide conditions, coastal
   ecosystem-relevant variability, and computational performance for
   marine-resource applications.

   `NOAA publication record and abstract
   <https://repository.library.noaa.gov/view/noaa/56146>`_.

Idealized dynamics and mesoscale parameterization
--------------------------------------------------

**Perezhogin et al. (2024).**
`A Stable Implementation of a Data-Driven Scale-Aware Mesoscale
Parameterization <https://doi.org/10.1029/2023MS004104>`_.
*Journal of Advances in Modeling Earth Systems*, 16, e2023MS004104.

   **Parameterization development.** Implements the Zanna--Bolton
   data-driven momentum-flux parameterization in MOM6 and evaluates it in
   Double Gyre and NeverWorld2 configurations. Connects idealized model
   experiments to the development of mesoscale closures.

   `Author-hosted published paper
   <https://adcroft.github.io/assets/pdf/perezhogin_et_al_JAMES_2024.pdf>`_.

**Marques et al. (2022).**
`NeverWorld2: an idealized model hierarchy to investigate ocean mesoscale
eddies across resolutions <https://doi.org/10.5194/gmd-15-6567-2022>`_.
*Geoscientific Model Development*, 15, 6567--6579.

   **Idealized model hierarchy.** Uses MOM6 for an adiabatic, wind-driven
   basin and re-entrant channel spanning both hemispheres. Examines
   circulation, energetics, and mesoscale eddies across a hierarchy of
   horizontal resolutions.

Find more research
--------------------

The GMD/Ocean Science inter-journal special issue
`Development and deployment of regional ocean configurations for Modular
Ocean Model 6 (MOM6)
<https://gmd.copernicus.org/articles/special_issue1241.html>`_ collects
additional regional configuration and application papers.

The :doc:`zzbibliography` contains references cited throughout the
scientific and implementation documentation. Its scope is broader than
papers using MOM6: it also includes foundational methods and theory.

Suggest an addition
---------------------

To extend this page, provide the published citation, DOI, and a sentence
explaining how the study uses MOM6. Include the relevant model or
configuration name for coupled-model studies. A citation to a MOM6 paper
alone does not establish that the study used MOM6.
