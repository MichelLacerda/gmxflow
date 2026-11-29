from gmxflow.pipeline import PipelineBuilder
from gmxflow.project import Project


def build_pipeline(project: Project) -> PipelineBuilder:
    """Declare the workflow used by this example in Jupyter and the CLI."""
    return (
        project.pipeline.prepare()
        .ligand_topology()
        .protein_topology()
        .assemble_complex()
        .box()
        .solvate()
        .prepare_ions()
        .add_ions()
        .prepare_energy_minimization()
        .energy_minimization()
        .prepare_nvt()
        .nvt_equilibration()
        .prepare_npt()
        .npt_equilibration()
        .prepare_production()
        .production()
        .remove_periodic_jumps()
        .center_trajectory()
        .fit_trajectory()
        .analyze()
        .thermodynamics()
        .plots()
        .report()
    )
