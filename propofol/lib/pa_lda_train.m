function M = pa_lda_train(X, y)
% PA_LDA_TRAIN  Linear discriminant, written out so no toolbox is needed and so
% every step of it can be explained in the report.
% X is one row per epoch, one column per feature. y is a column of class numbers.
M.classes = unique(y(:))';
M.mu = []; M.prior = [];
[n, d] = size(X);
M.m = mean(X,1); M.s = std(X,0,1); M.s(M.s==0) = 1;
Z = (X - M.m)./M.s;                        % standardise, so no feature dominates
Sw = zeros(d);
for k = 1:numel(M.classes)
    idx = (y == M.classes(k));
    mk  = mean(Z(idx,:),1);
    M.mu(k,:)  = mk;
    M.prior(k) = sum(idx)/n;
    Zc = Z(idx,:) - mk;
    Sw = Sw + Zc'*Zc;
end
Sw = Sw/max(1, n - numel(M.classes));
M.Si = pinv(Sw + 1e-6*eye(d));             % pooled covariance, inverted safely
end
