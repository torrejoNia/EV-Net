# Additional experiments

Analyses that support design choices in EV-Net. They are not part of the R
package: this folder is listed in `.Rbuildignore`, so it is not included
when the package is built or installed.

| Experiment | Question |
|---|---|
| [signal_directionality_experiment](signal_directionality_experiment/) | When all nodes of the ligand–signaling network are used as seeds, can the signal flow back from downstream nodes to ligands? |
| [nichenet_comparison](nichenet_comparison/) | On the same inputs, how many EV cargo can NicheNet and EV-Net score, and do they agree on the ligands both can score? |
| [bias_analysis](bias_analysis/) | Do EV cargo activity scores reflect network position, transcriptional regulator annotation or popularity? |
| [signalling_only](signalling_only/) | Which EV cargo remain top-ranked when scored only through signalling, without their own gene regulatory links? |
| [parameter_sensitivity](parameter_sensitivity/) | How much do the EV cargo rankings depend on the damping factor and `ltf_cutoff` used to build the matrix? |
