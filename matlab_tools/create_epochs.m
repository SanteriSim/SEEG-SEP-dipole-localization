function data_out = create_epochs(data_in, t_pre, t_post)
% Divides data into epochs according to triggers.
% Parameters
%   data_in: fieldtrip struct (output from ft_preprocessing) with a single trial representing the
%            continuous recording. Requires an additional field .triggers - a
%            vector of indices corresponding to the time-instances of the stimuli.
%   t_pre: length of the prestimulus interval (s)
%   t_post: length of the poststimulus interval (s)
% @ Santeri Simanainen
    n_trials = length(data_in.triggers);
    n_time = data_in.sampleinfo(2);

    % fieldtrip .trl definition
    trl = zeros(n_trials, 3);
    n_pre = ceil(data_in.fsample*t_pre);
    n_post = ceil(data_in.fsample*t_post);
    for i = 1:n_trials
        trl(i, 1) = data_in.triggers(i)+n_pre;
        trl(i, 2) = data_in.triggers(i)+n_post;
        trl(i, 3) = n_pre;
    end    
    
    % Divide to epochs
    cfg.trl = trl;
    data_out = ft_redefinetrial(cfg, data_in);
    

    % Some postprocessing to avoid NaN values:

    % In case the prestimulus interval in first is shorter than t_before:
    if trl(1,1) < 1
        n_nan = 1-trl(1,1);
        if data_out.time{1,1}(2*n_nan+1) < 0
            % If enough pre-stimulus data -> reflection padding
            data_out.trial{1,1}(:,1:n_nan) = flip(data_out.trial{1,1}(:,n_nan+2:2*n_nan+1), 2);
            data_out.sampleinfo = data_out.sampleinfo + n_nan;
        else
            % Otherwise just remove the first trial
            data_out.trial(1) = [];
            data_out.time(1) = [];
            data_out.sampleinfo(1,:) = [];
        end
    end

    % Pad the last trial with zeros if the poststimulus interval is shorter
    % than t_after (Just for convenience)
    if trl(end,2) > n_time
        data_out.trial{end}(isnan(data_out.trial{end})) = 0;
    end
    
end

