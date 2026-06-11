function test_ = test_default(test_)
%TEST_DEFAULT Default experiment/driver settings.

% Specify the name and special parameter of the current test type                
if test_.type_num == 1
    test_.name = "single";
elseif test_.type_num == 2
    test_.name = "temporalorder";
    test_.CFL_min         = 1;
    test_.CFL_max         = 100;
    test_.CFL_sample_size = 20;
    test_.grid_size_num   = 2;
    test_.grid_size       = [128 128; 256 256];
    % test_.grid_size_num   = 1;
    % test_.grid_size       = [256 256];
    test_.ref_index       = [4, 5];
elseif test_.type_num == 3
    test_.name = "GIF";
end

% Output control
test_.out_dir   = "Output_files";     % root directory for all outputs
test_.save_data = true;         % save results to disk
test_.plot_fig  = true;         % generate plots
test_.verbose   = true;         % print runtime information


end