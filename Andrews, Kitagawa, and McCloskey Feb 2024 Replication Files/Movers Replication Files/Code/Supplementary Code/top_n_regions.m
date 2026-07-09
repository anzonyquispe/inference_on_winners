function targetedRegions = top_n_regions(table_input, region_type, sort_var, num_obs_saved)
% Returns top n regions of input matrix, sorted by a sorting variable.
    table_input = sortrows(table_input, sort_var, 'descend');
    table_input = table_input(1:num_obs_saved, :);
    table_input = sortrows(table_input, region_type, 'ascend');
    targetedRegions = table_input.(region_type);
end
