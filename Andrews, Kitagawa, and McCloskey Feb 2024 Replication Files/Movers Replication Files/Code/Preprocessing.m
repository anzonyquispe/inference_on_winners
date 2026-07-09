function [] = Preprocessing()
%% Trim the population dataset
population = readtable('population2000.csv');
population=population(:,ismember(population.Properties.VariableNames, {'cz','czname','pop2000'}));
writetable(population,'Data/Processed Data/Population_data.csv');

%% Merge and trim the voucher datasets
TRACT_AK_MN_2018 = readtable('TRACT_AK_MN_2018.csv');
TRACT_MO_WY_2018 = readtable('TRACT_MO_WY_2018.csv');
TRACT_2018 = [TRACT_AK_MN_2018 ; TRACT_MO_WY_2018];
TRACT_2018 = TRACT_2018(ismember(TRACT_2018.program_label, {'Housing Choice Vouchers'}),:);
TRACT_2018=TRACT_2018(:,ismember(TRACT_2018.Properties.VariableNames, {'code','number_reported','people_total','pct_2adults','pct_1adult'}));

clear opts TRACT_AK_MN_2018 TRACT_MO_WY_2018;

%% Start with tract_covariates. Then fill in the remaining columns
kfrValues = readtable('tract_covariates.csv');
kfrValues=kfrValues(:,ismember(kfrValues.Properties.VariableNames, {'state','county','tract','cz','czname','gsmn_math_g3_2013','poor_share2010'}));

kfrValues(:,end+1:end+2)={NaN};
kfrValues(:,end+1:end+3)={0};
kfrValues.Properties.VariableNames([8 9 10 11 12]) = {'kfr_pooled_pooled_p25' 'kfr_pooled_pooled_p25_se' 'voucher_pop' 'voucher_child_pop' 'voucher_child_households'};

outcomes = readtable('tract_outcomes_simple.csv');

for n=1:size(kfrValues,1)
    state = kfrValues.state(n,:);
    county = kfrValues.county(n,:);
    tract = kfrValues.tract(n,:);

    dummy_outcomes = logical((state == outcomes.state).*(county == outcomes.county).*(tract == outcomes.tract));
    dummy_TRACT_2018 = 10^9*state+10^6*county+tract == TRACT_2018.code;
    
    if sum(dummy_outcomes>=1)
        kfr_pooled_pooled_p25 = outcomes.kfr_pooled_pooled_p25(dummy_outcomes);
        kfr_pooled_pooled_p25_se = outcomes.kfr_pooled_pooled_p25_se(dummy_outcomes);
        
        kfrValues{n,8} = kfr_pooled_pooled_p25;
        kfrValues{n,9} = kfr_pooled_pooled_p25_se;
    end
    
    if sum(dummy_TRACT_2018>=1)
        people_total = max(TRACT_2018.people_total(dummy_TRACT_2018),0);
        number_reported = max(TRACT_2018.number_reported(dummy_TRACT_2018),0);
        pct_2adults = max(TRACT_2018.pct_2adults(dummy_TRACT_2018),0)/100;
        pct_1adult = max(TRACT_2018.pct_1adult(dummy_TRACT_2018),0)/100;

        kfrValues{n,10} = people_total;
        kfrValues{n,11} = people_total-number_reported*(1-pct_2adults-pct_1adult)-number_reported*pct_1adult-number_reported*2*pct_2adults;
        kfrValues{n,12} = number_reported*(pct_2adults+pct_1adult);
    end      
end
kfrValues(isnan(kfrValues.kfr_pooled_pooled_p25) | isnan(kfrValues.kfr_pooled_pooled_p25_se),:) = [];
writetable(kfrValues,'Data/Processed Data/Processed_Data.csv');

end