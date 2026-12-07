    function [col_] = get_col(S3_,S3max,S3min)
            Ncols =256;
            heights = jet(Ncols);
            delta_ = S3max - S3min;
            if delta_ > 1e-6
                colind_ = round(Ncols*(S3_ - S3min)/delta_);
            else
                colind_ = round(Ncols/2);
            end

        colind_ = max([1, colind_]);
        colind_ = min([numel(heights), colind_]);
        col_ = heights(colind_, :);
    end
