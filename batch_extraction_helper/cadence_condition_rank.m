function r = cadence_condition_rank(cond)
%CADENCE_CONDITION_RANK  Sort order of the Condition labels in the summaries.
%
%   r = cadence_condition_rank(cond)    % string array -> double, same size
%
%   Baseline and untagged recordings 0, VEH 1, IP 2, OLDISO 3, anything else 4.
%   Ties (several concentrations of one drug) are broken by the caller.
%   See cadence_parse_recording_name for where the labels come from.
    cond = string(cond);  cond(ismissing(cond)) = "";
    r = 4 * ones(size(cond));
    r(cond == "" | cond == "Baseline") = 0;
    r(cond == "VEH")    = 1;
    r(cond == "IP")     = 2;
    r(cond == "OLDISO") = 3;
end
