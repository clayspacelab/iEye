function [ii_trial,ii_cfg] = rsvp_prf_collectTrials(ii_data,ii_cfg,ii_sacc,fix_epoch,excl_criteria,save_chans)
%RSVP_PRF_COLLECTTRIALS Collect each trial's data and trial-level exclusion flags
%
%   [ii_trial,ii_cfg] = rsvp_prf_collectTrials(ii_data,ii_cfg,ii_sacc,fix_epoch)
%   [ii_trial,ii_cfg] = rsvp_prf_collectTrials(...,fix_epoch,excl_criteria)
%   [ii_trial,ii_cfg] = rsvp_prf_collectTrials(...,fix_epoch,excl_criteria,save_chans)
%
%   For the RSVP and RDK pRF tasks, one trial is one bar sweep (as defined
%   by ii_definetrial in rsvp_prf_preproc). Adapted from iEye's ii_scoreMGS,
%   without its target, response and saccade-scoring features.
%
% Inputs:
%   fix_epoch:     XDAT value(s) during which the subject should be
%                  fixating (required); used for exclusion code 13
%   excl_criteria: struct with any of these fields (default in brackets):
%                  - drift_thresh [2.5]: deg; flag the trial (code 11) if
%                    its drift correction was larger than this
%                  - fix_thresh [2.5]: deg; flag the trial (code 13) if any
%                    fixation during fix_epoch was farther than this from
%                    (0,0)
%                  - fix_window [0.75]: deg; radius of the circular window
%                    around (0,0) used for pct_out_fix (not an exclusion
%                    criterion, just a measure of data quality)
%   save_chans:    channels to save for each trial (default: the channels
%                  saccades were extracted from (from ii_sacc), plus Pupil,
%                  XDAT and Velocity)
%
% Output ii_trial:
%   <chan>:     n_trials x 1 cell, each trial's samples of each save_chans
%               channel
%   drift_amt:  n_trials x 2 drift correction applied to each trial (if
%               drift correction was run)
%   excl_trial: n_trials x 1 cell, exclusion codes flagged for each trial:
%               11 = drift correction larger than drift_thresh
%               13 = fixation during fix_epoch farther than fix_thresh
%                    from (0,0)
%   n_sacc:     n_trials x 1 number of saccades in each trial that start
%               during fix_epoch (only saccades that passed the
%               ii_findsaccades thresholds)
%   The fixation metrics below (pct_out_fix, sacc_s) are computed over
%   usable data only: samples during fix_epoch where X and Y are not NaN
%   (i.e. not removed by blink correction or censoring). Missing data are
%   reported separately (pct_missing, fix_time_valid), so trials or runs
%   with too little usable data can be excluded downstream. Note that
%   missing data may not be missing at random (e.g. saccades during
%   blinks, or tracking loss when gaze moves far from fixation), so these
%   metrics may underestimate fixation problems in trials with a lot of
%   missing data.
%
%   pct_missing: n_trials x 1 proportion (0-1, not %) of the trial's
%               samples during fix_epoch that are missing (NaN in X or Y)
%   fix_time_valid: n_trials x 1 usable time during fix_epoch (s)
%   pct_out_fix: n_trials x 1 proportion (0-1, not %) of the trial's
%               usable samples during fix_epoch farther than fix_window
%               from (0,0), computed from X and Y after drift correction.
%               NaN if the trial has no usable data.
%   sacc_s:     n_trials x 1 saccades per second of usable data:
%               n_sacc / fix_time_valid. NaN if the trial has no usable
%               data. (Saccades right next to a gap may go undetected, so
%               this can slightly underestimate the rate.)
%   run:        run-level metrics:
%               - n_sacc: total saccades during fix_epoch (sum of n_sacc)
%               - sacc_s: n_sacc / total usable time during fix_epoch
%                 (saccades/s)
%               - pct_missing: proportion (0-1) of the run's samples during
%                 fix_epoch that are missing (NaN in X or Y) after all
%                 preprocessing (same samples as the trial-level
%                 pct_missing)
%   trialinfo:  copy of ii_cfg.trialinfo, if present
%   params:     fix_epoch, excl_criteria and save_chans used
%   edf_file, tr_excl, sweep_dir: run-level info used by
%               rsvp_prf_plotQC_exclusions (sweep_dir only if
%               ii_cfg.task_timing is present)
%
% ii_cfg is returned unchanged.
%
% See also rsvp_prf_preproc, rsvp_prf_plotQC_exclusions, ii_combineruns.

% Tommy Sprague, 6/11/2018 (ii_scoreMGS); adapted for RSVP/RDK pRF tasks

%% check inputs & set defaults
if nargin < 4 || isempty(fix_epoch)
    error('rsvp_prf_collectTrials:noFixEpoch', ...
        'fix_epoch (XDAT value(s) during which the subject should fixate) must be given');
end

excl_default.drift_thresh = 2.5; % deg
excl_default.fix_thresh   = 2.5; % deg
excl_default.fix_window   = 0.75; % deg
if nargin < 5 || isempty(excl_criteria)
    excl_criteria = struct();
end
unknown = setdiff(fieldnames(excl_criteria), fieldnames(excl_default));
if ~isempty(unknown)
    error('rsvp_prf_collectTrials:unknownCriteria', 'Unknown excl_criteria field(s): %s (allowed: %s)', ...
        strjoin(unknown, ', '), strjoin(fieldnames(excl_default), ', '));
end
default_fields = fieldnames(excl_default);
for ee = 1:numel(default_fields)
    if ~isfield(excl_criteria, default_fields{ee})
        excl_criteria.(default_fields{ee}) = excl_default.(default_fields{ee});
    end
end

% channels saccades were extracted from (ii_sacc has a <chan>_trace field
% for each), e.g. {'X','Y'}
sacc_fields = fieldnames(ii_sacc);
is_trace = endsWith(sacc_fields, '_trace');
which_chans = extractBefore(sacc_fields(is_trace), '_trace');

if nargin < 6 || isempty(save_chans)
    save_chans = [which_chans(:).' {'Pupil','XDAT','Velocity'}];
end

% fixation channels for the fixation check (made by ii_findfixations)
fix_chans = strcat(which_chans, '_fix');
if ~all(isfield(ii_data, fix_chans))
    error('rsvp_prf_collectTrials:noFixChans', 'ii_data is missing fixation channel(s) %s; run ii_findfixations first', ...
        strjoin(fix_chans(~isfield(ii_data, fix_chans)), ', '));
end


%% collect trials
n_trials = ii_cfg.numtrials;
for cc = 1:numel(save_chans)
    ii_trial.(save_chans{cc}) = cell(n_trials, 1);
end

has_drift = isfield(ii_cfg, 'drift');
if has_drift
    ii_trial.drift_amt = ii_cfg.drift.amt;
end

ii_trial.n_sacc = zeros(n_trials,1);
ii_trial.pct_missing = nan(n_trials,1);
ii_trial.fix_time_valid = zeros(n_trials,1);
ii_trial.pct_out_fix = nan(n_trials,1);
ii_trial.excl_trial = cell(n_trials, 1);

if isfield(ii_cfg, 'trialinfo')
    ii_trial.trialinfo = ii_cfg.trialinfo;
end

ii_trial.params.fix_epoch     = fix_epoch;
ii_trial.params.excl_criteria = excl_criteria;
ii_trial.params.save_chans    = save_chans;

% distance of the current fixation from (0,0) at every sample
fix_dist = zeros(size(ii_data.(fix_chans{1})));
for cc = 1:numel(fix_chans)
    fix_dist = fix_dist + ii_data.(fix_chans{cc}).^2;
end
fix_dist = sqrt(fix_dist);
in_fix_epoch = ismember(ii_data.XDAT, fix_epoch);
% usable samples (not removed by blink correction or censoring)
is_valid = ~isnan(ii_data.X) & ~isnan(ii_data.Y);

%corresponds to "lenient" of scoreMGS...but again, just looking at data
%quality
which_sacc = ismember(ii_sacc.epoch_start,fix_epoch);

for tt = 1:n_trials
    in_trial = ii_cfg.trialvec == tt;

    % each trial's data from each channel
    for cc = 1:numel(save_chans)
        ii_trial.(save_chans{cc}){tt} = ii_data.(save_chans{cc})(in_trial);
    end

    %count saccades per/trial in fixation window (that meet the global
    %saccade threshold set in ii_params)
    ii_trial.n_sacc(tt) = sum(which_sacc & ii_sacc.trial_start==tt);

    %missing and usable data during the fixation epoch
    trial_fix = in_trial & in_fix_epoch;
    valid_fix = trial_fix & is_valid;
    ii_trial.pct_missing(tt) = 1 - sum(valid_fix)/sum(trial_fix);
    ii_trial.fix_time_valid(tt) = sum(valid_fix)/ii_cfg.hz;

    %to account for smooth eye movements and other issues, also compute
    %proportion of usable data outside a specified (circular) window
    if any(valid_fix)
        xy_r_trial = sqrt(ii_data.X(valid_fix).^2 + ii_data.Y(valid_fix).^2);
        ii_trial.pct_out_fix(tt) = mean(xy_r_trial > excl_criteria.fix_window);
    end

    % 11: drift correction too big
    if has_drift && sqrt(sum(ii_cfg.drift.amt(tt,:).^2)) > excl_criteria.drift_thresh
        ii_trial.excl_trial{tt}(end+1) = 11;
    end

    % 13: fixation away from center while subject should be fixating
    if any(fix_dist(in_trial & in_fix_epoch) > excl_criteria.fix_thresh)
        ii_trial.excl_trial{tt}(end+1) = 13;
    end
end

%saccade rate per second of usable data (0/0 = NaN for trials with no
%usable data)
ii_trial.sacc_s = ii_trial.n_sacc ./ ii_trial.fix_time_valid;
ii_trial.sacc_s(ii_trial.fix_time_valid == 0) = NaN;

%run-level metrics (computed over all data, not averaged over trials)
ii_trial.run = struct();
ii_trial.run.n_sacc = sum(ii_trial.n_sacc);
ii_trial.run.sacc_s = ii_trial.run.n_sacc / sum(ii_trial.fix_time_valid);
run_fix = in_fix_epoch & ii_cfg.trialvec > 0;
xy_r = sqrt(ii_data.X(run_fix & is_valid).^2 + ii_data.Y(run_fix & is_valid).^2);
ii_trial.run.pct_out_fix = mean(xy_r > excl_criteria.fix_window);
%proportion of missing samples during fix_epoch in the run (after all
%preprocessing; same samples as the trial-level pct_missing)
ii_trial.run.pct_missing = 1 - sum(run_fix & is_valid)/sum(run_fix);

%% run-level info (for rsvp_prf_plotQC_exclusions)
ii_trial.edf_file = ii_cfg.edf_file;
ii_trial.tr_excl  = ii_cfg.tr_excl;
if isfield(ii_cfg, 'task_timing')
    ii_trial.sweep_dir = ii_cfg.task_timing.sweep_dir; % n_trials x 1 direction labels
end

end
