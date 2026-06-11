function validate_test(test_)
    assert(ismember(test_.type_num, 1:6), ...
        'Unsupported test_.type_num = %d', test_.type_num);
end