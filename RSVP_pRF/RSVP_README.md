Overview:
This is a subpackage of iEye that has been configured to work with eye tracking collected with the RSVP pRF task. Despite the name, this will also work with legacy RDK task data. See rsvp_prf_analysis.m for an example RSVP preprocessing script, and rdk_prf_analysis.m for an example RDK preprocessing script.

Using this software to process pRF data:
Everything specific to RSVP data will be located under the RSVP_pRF/ directory. The software uses the task parameters (screen size, TR, number of bars, etc.) to configure the data and resulting plots. For RSVP data, get them from either:
- a copy of rsvp_params.txt (the parameters file that configures how the RSVP program will be run), loaded with rsvp_prf_loadparams.m, or
- the *_summary.csv written by the RSVP task for each run, loaded with rsvp_read_params.m

For RDK data, parameters are read from each run's task .mat file with rdk_read_params.m (TR must be given).
Configure your analysis parameters as you normally would with iEye. Analysis parameters in the example scripts have been found to work well on pRF data, but your mileage may vary.
Whole sweeps/runs are scored for large drift correction, fixation far from center, and number of saccades (rsvp_prf_collectTrials.m). Currently the only criterion used to flag TRs is presence of a saccade. 
For all other specifications, default to general iEye instructions.


Additions to iEye for pRF:
main functions:
- rsvp_prf_preproc.m (variant of ii_preproc.m)
	- Calls scripts unique to RSVP/RDK, calls ii_extractsaccades.m earlier in stream
- rsvp_prf_collectTrials.m (variant of ii_scoreMGS.m)
	- Collects trials (one per bar sweep), flags exclusions, computes fixation metrics
- rsvp_prf_plottimeseries.m (variant of ii_plottimeseries.m)
	- Added TR structure, trace of X,Y location of stimuli on screen
- rsvp_prf_plotQC_exclusions.m
	- Plot matrix of flagged TRs to evaluate parameter changes and identify patterns
- rsvp_prf_proc.m
	- Process task parameters and adds to data, select TRs to flag for further inspection
- rsvp_prf_loadparams.m
	- Load parameters from rsvp_params.txt to properly configure analysis
- rsvp_read_params.m
	- Load parameters from the name/value block of an RSVP summary CSV
- rsvp_read_summary_table.m
	- Load the trial table of an RSVP summary CSV
- rdk_read_params.m
	- Load parameters from an RDK task .mat file, with field names changed to match to RSVP
helper functions:
- rsvp_parse_value.m
	- Convert a parameter value written by the RSVP task (Python-style text) to a MATLAB value
- rdk_relabel_xdat.m
	- Relabel RDK sweep epochs to match the RSVP XDAT convention
- rsvp_fix_last_xdat.m
	- End the last RSVP trial at its true end time in runs where the task did not mark it
- rsvp_prf_extract_task_timing.m
	- Get sample indices and bar position of every bar step and TR (RSVP and RDK)
