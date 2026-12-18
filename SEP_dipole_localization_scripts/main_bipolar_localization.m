set_paths
%%
clear
close all

subject_dir = '...';
cond = '...'; %left or right

seeg_dir = ['SEP_dipole_localization_files/seeg/', subject_dir];
results_dir = ['SEP_dipole_localization_files/results/', subject_dir];
fwd_dir = ['SEP_dipole_localization_files/forward_models/', subject_dir];

load([seeg_dir, 'SEP_', cond])
load([fwd_dir, 'elecs'])
load([results_dir, 'N20_ground_truth'])

if strcmp(cond, 'left')
    ref = 1e-3*ref_righthm;
else
    ref = 1e-3*ref_lefthm;
end

% Bipolar rereference
% Get shaft labels and contact id
tmp = split(SEP.label, ' ');
shaft_label = tmp(:,1); contact_id = tmp(:,2);
contact_index = 1:length(SEP.label);

% For each shaft, form leads from adjacent contacts
shafts = unique(shaft_label, 'stable');

N_leads = length(SEP.label)-length(shafts);

SEP_bipolar.avg = nan(N_leads, size(SEP.avg, 2));
SEP_bipolar.time = SEP.time;
SEP_bipolar.label = cell(N_leads, 1);

ptr = 1;
for i = 1:length(shafts)
    id = strcmp(shaft_label, shafts{i});
    N_contacts = sum(id);

    cid_tmp = contact_id(id);
    [~, ord] = sort(str2double(cid_tmp));
    cid_tmp = cid_tmp(ord);

    indices = contact_index(id);
    indices_ordered = indices(ord);

    for j = 2:N_contacts
        SEP_bipolar.label{ptr} = [shafts{i} ' ' cid_tmp{j} '-' cid_tmp{j-1}];
        SEP_bipolar.avg(ptr,:) = SEP.avg(indices_ordered(j),:) - SEP.avg(indices_ordered(j-1),:);
        ptr = ptr + 1;
    end
end
% Find bipolar lead with maximum N20
load([results_dir, 'fit_N20_', cond])
[~, ti] = min(abs(SEP.time - t_peak));
[test, li] = max(abs(SEP_bipolar.avg(:, ti)));
label_max = SEP_bipolar.label{li};

tmp = split(label_max, ' ');
shaft = tmp{1}; dif = tmp{2};
lead = split(dif, '-');

ci_1 = find(strcmp(SEP.label, [shaft ' ' lead{1}]));
ci_2 = find(strcmp(SEP.label, [shaft ' ' lead{2}]));

r_bip = (elecs.p(ci_1,:) + elecs.p(ci_2,:))/2;

save([results_dir 'r_bip_' cond], 'r_bip');
%% Sanity check
f1 = figure; hold on
f1.Position = [613,353,829,475];
tinds = 1e3*SEP.time > -40 & 1e3*SEP.time < 100; 
plot(1e3*SEP.time(tinds), SEP_bipolar.avg(:,tinds), 'linewidth', 1, 'Color', [0 0 0 0.3])
plot(1e3*SEP.time(tinds), SEP_bipolar.avg(li,tinds), 'linewidth', 1, 'Color', [1 0 0 0.3])
xlabel('Time (ms)', 'fontsize', 16)
ylabel('Voltage (\muV)', 'fontsize', 16)

f2 = figure;
f2.Position = [613,353,829,475];
tinds = 1e3*SEP.time > -40 & 1e3*SEP.time < 100; 
plot(1e3*SEP.time(tinds), SEP.avg(:,tinds), 'linewidth', 1, 'Color', [0 0 0 0.3])
xlabel('Time (ms)', 'fontsize', 16)
ylabel('Voltage (\muV)', 'fontsize', 16)
