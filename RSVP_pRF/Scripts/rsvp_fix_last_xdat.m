function [ii_data,ii_cfg] = rsvp_fix_last_xdat(ii_data,ii_cfg,rsvp_params,epoch_chan,check_timing)
%RSVP_FIX_LAST_XDAT End the last trial of an RSVP run at its true end time
%   [ii_data,ii_cfg] = rsvp_fix_last_xdat(ii_data,ii_cfg,rsvp_params)
%   [ii_data,ii_cfg] = rsvp_fix_last_xdat(ii_data,ii_cfg,rsvp_params,epoch_chan,check_timing)
%
%   In some RSVP runs, the run was extended with blank TRs
%   after the last sweep, but the task didn't send an epoch code at the end
%   of the last trial. The last trial's XDAT 2 (sweep) therefore continues
%   through the blank period until the run's end code (xDAT 111), and iEye
%   treats the last trial as longer than it was.
%
%   This function ends the last trial at its onset (start of its XDAT 1)
%   plus the last trial's duration. Samples after that are relabeled 0,
%   i.e. not in any trial.
%
%   Run BEFORE ii_trim: ii_trim (valid_epochs [1 2]) then removes the
%   relabeled samples, just as it removes the data after the end code in a
%   run without the bug, so saccade/fixation detection, drift correction
%   and plots never see the blank period. (The function also works after
%   ii_trim; the relabeled samples are then kept, are not in any trial,
%   and are not drift-corrected.)
%
%   The last trial's duration comes from rsvp_params.trial_dur(end), which
%   the task records on its own clock. trial_dur(k) is the time from trial
%   k's onset to trial k+1's onset (loading period + sweep).
%
%   If rsvp_params has no trial_dur, the last trial's duration is
%   estimated as the mean measured length of trials 2..n-1. Trial 1 is
%   left out because its timing is the least reliable. To check the estimate, 
%   trials 2..n-1 are always compared with
%   their mean: if any differs by more than WARN_MS a warning is given,
%   and by more than ERR_MS an error is thrown (e.g. if an XDAT message was
%   lost, or the recording has gaps). 
%
%   Optional timing check (check_timing = true; default: false): 
%   also compares every trial
%   1..n-1 with its expected length (trial_dur(k), or the mean of trials
%   2..n-1 if trial_dur is missing), with the same WARN_MS/ERR_MS
%   thresholds. This includes trial 1.
%
%   A warning is given whenever the last trial is shortened. If the last
%   trial is within WARN_MS of its duration (i.e. the run doesn't have the
%   bug), the data are left unchanged without a warning. If it is shorter
%   than its duration by more than WARN_MS (e.g. the recording stopped
%   early), a warning is given and the data are left unchanged.
%
% Inputs:
%   rsvp_params: output of rsvp_read_params (uses n_trials, and trial_dur
%                in s if present)
%   epoch_chan:  channel name containing epoch label (default 'XDAT')
%   check_timing: true to check every trial 1..n-1 against its expected
%                length (default false; see above)
%
%   Outputs saved in ii_cfg.fix_last_xdat:
%   - relabeled_idx: indices of the samples set to 0, into the data as
%     passed in (i.e. before ii_trim if run before it; they were all
%     labeled 2)
%   - n_relabeled: number of samples set to 0
%   - last_dur_s: duration the last trial was set to (s)
%   - last_dur_source: 'trial_dur' or 'mean of trials 2-<n-1>'
%   - other_trial_resid_ms: for trials 1..n-1, measured length minus
%     trial_dur, or minus the mean of trials 2..n-1 if trial_dur is
%     missing (ms; computed whether or not it was checked)
%   - checked_trials: logical, which of trials 1..n-1 were checked
%
%   See also rsvp_read_params, ii_trim, ii_definetrial, rdk_relabel_xdat,
%   rsvp_prf_preproc.

WARN_MS = 50;      % warn if a trial's length differs from its expected length by more than this
ERR_MS = 200;       % error if it differs by more than this
TRIAL_EPOCHS = [1 2]; % XDAT 1 = loading period, 2 = sweep
OUT_VALUE = 0;     % label for samples after the corrected end of the last trial

if nargin < 4 || isempty(epoch_chan)
    epoch_chan = 'XDAT';
end
if nargin < 5 || isempty(check_timing)
    check_timing = false;
end

n_trials = rsvp_params.n_trials;
has_trial_dur = isfield(rsvp_params,'trial_dur') && ~isempty(rsvp_params.trial_dur);
if has_trial_dur
    trial_dur = rsvp_params.trial_dur(:);
    if numel(trial_dur) ~= n_trials
        error('rsvp_fix_last_xdat:trialDurCount', ...
            'trial_dur has %i trials but n_trials is %i', numel(trial_dur), n_trials);
    end
else
    if n_trials < 3
        error('rsvp_fix_last_xdat:noTrialDur', ...
            'rsvp_params has no trial_dur and the run has no trials 2..n-1 to estimate it from');
    end
end
hz = ii_cfg.hz;

orig_xdat = ii_data.(epoch_chan);
xdat = orig_xdat(:);
n_samp = numel(xdat);

% trial onsets (first sample of each XDAT 1 run) and the last sample of each
% trial (before the next onset, or before leaving the trial epochs)
is_one = xdat == 1;
on_idx = find(is_one & [true; ~is_one(1:end-1)]);
if numel(on_idx) ~= n_trials
    error('rsvp_fix_last_xdat:trialCount', ...
        'Found %i trial onsets (%s = 1) but the run has %i trials; can''t tell which trial is last', ...
        numel(on_idx), epoch_chan, n_trials);
end
in_trial = ismember(xdat, TRIAL_EPOCHS);
end_idx = zeros(n_trials,1);
for tt = 1:n_trials
    last = on_idx(tt) - 1 + find(~in_trial(on_idx(tt):end), 1) - 1;
    if isempty(last), last = n_samp; end
    if tt < n_trials, last = min(last, on_idx(tt+1) - 1); end
    end_idx(tt) = last;
end
meas_s = (end_idx - on_idx + 1) / hz;

% expected length of the last trial, and how far the other trials are from
% their expected length (ms)
if has_trial_dur
    last_dur = trial_dur(end);
    resid_ms = (meas_s(1:end-1) - trial_dur(1:end-1)) * 1000;
    dur_source = 'trial_dur';
else
    % trial 1 left out of the estimate: its timing is the least reliable
    % (e.g. first sweep ~35-40 ms long in some sessions)
    last_dur = mean(meas_s(2:end-1));
    resid_ms = (meas_s(1:end-1) - last_dur) * 1000;
    dur_source = sprintf('mean of trials 2-%i', n_trials-1);
end

% which trials to check: all of 1..n-1 if check_timing; otherwise only the
% trials the mean was taken from (none if trial_dur is used)
checked = false(n_trials-1,1);
if check_timing
    checked(:) = true;
elseif ~has_trial_dur
    checked(2:end) = true;
end
max_resid = max([0; abs(resid_ms(checked))]);
n_keep = round(last_dur * hz);   % samples to keep in the last trial
extra_ms = (meas_s(end) - last_dur) * 1000;

% if trial_dur is missing, say so only when something is reported below
% (timing warning/error, last trial too short, or last trial shortened)
if ~has_trial_dur && (max_resid > WARN_MS || abs(extra_ms) > WARN_MS)
    warning('rsvp_fix_last_xdat:noTrialDur', ...
        'rsvp_params has no trial_dur; estimated the last trial''s duration from trials 2-%i', n_trials-1);
end

% check the other trials against their expected length
bad_str = @(thr) ['[' strtrim(sprintf('%i ', find(checked & abs(resid_ms) > thr))) ']'];
if max_resid > ERR_MS
    error('rsvp_fix_last_xdat:timingMismatch', ...
        ['Trial lengths in %s differ from the %s by up to %.0f ms (error threshold %i ms; trials %s); ' ...
         'can''t trust it to end the last trial'], ...
        epoch_chan, dur_source, max_resid, ERR_MS, bad_str(ERR_MS));
elseif max_resid > WARN_MS
    warning('rsvp_fix_last_xdat:timingMismatch', ...
        'Trial lengths in %s differ from the %s by up to %.0f ms (warning threshold %i ms; trials %s)', ...
        epoch_chan, dur_source, max_resid, WARN_MS, bad_str(WARN_MS));
end

% end the last trial at onset + last_dur
if extra_ms < -WARN_MS
    warning('rsvp_fix_last_xdat:lastTrialShort', ...
        'Last trial in %s is %.0f ms shorter than expected (%s; recording may have stopped early); leaving %s unchanged', ...
        epoch_chan, -extra_ms, dur_source, epoch_chan);
    return;
elseif extra_ms <= WARN_MS
    return; % no fix needed
end

relabel = (on_idx(end) + n_keep):end_idx(end);
xdat(relabel) = OUT_VALUE;
ii_data.(epoch_chan) = reshape(xdat, size(orig_xdat));

warning('rsvp_fix_last_xdat:lastTrialFixed', ...
    ['Last trial (%i) in %s lasted %.3f s, %.3f s longer than expected (%.3f s, from %s); ' ...
     'relabeled its last %i samples to %i'], ...
    n_trials, epoch_chan, meas_s(end), extra_ms/1000, last_dur, dur_source, numel(relabel), OUT_VALUE);

% add history to ii_cfg
ii_cfg.history{end+1} = sprintf(['rsvp_fix_last_xdat - ended last trial (%i) in channel %s at onset + %.3f s ' ...
    '(from %s; was %.3f s); relabeled %i samples (%.2f s) to %i on %s'], ...
    n_trials, epoch_chan, last_dur, dur_source, meas_s(end), numel(relabel), numel(relabel)/hz, ...
    OUT_VALUE, datestr(now,30));
ii_cfg.fix_last_xdat.relabeled_idx = relabel(:);
ii_cfg.fix_last_xdat.n_relabeled = numel(relabel);
ii_cfg.fix_last_xdat.last_dur_s = last_dur;
ii_cfg.fix_last_xdat.last_dur_source = dur_source;
ii_cfg.fix_last_xdat.other_trial_resid_ms = resid_ms;
ii_cfg.fix_last_xdat.checked_trials = checked;

end
