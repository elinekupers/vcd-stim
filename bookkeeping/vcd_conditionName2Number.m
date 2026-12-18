function cond_nr = vcd_conditionName2Number(cond_name)

all_condition_names = vcd_getConditionNames;

% if cellfun(@isnan, all_condition_names)
%     warning('[%s]: Some condition numbers are NaN! Will return NaN',mfilename)
%     cond_nr(isnan(cond_nr))=NaN;
% end

[~,cond_nr] = ismember(cond_name, all_condition_names);

% Deal with bad inputs or edge cases
if isempty(cond_nr)
    warning('[%s]: Cannot find condition number for %s!',mfilename, cond_name{:})
end
    
if any(cond_nr==0)
    warning('[%s]: Cannot find condition number for %s! Will return NaN instead',mfilename, cond_name{(cond_nr==0)})
    cond_nr(cond_nr==0)=NaN;
end
