function get_data()
% Downloads the course data at first run, from the public TS114 course page
% (https://rtajan.github.io/ts114/): earthquake recordings, JMA filter, map of Japan.
    base = 'https://rtajan.github.io/assets/cours/TS114/';
    files = {'data/recording1.mat', 'jma_filter.mat', 'japan.fig'};
    for k = 1:numel(files)
        [~, name, ext] = fileparts(files{k});
        if ~isfile([name ext])
            fprintf('Downloading %s%s...\n', name, ext);
            websave([name ext], [base files{k}]);
        end
    end
end
