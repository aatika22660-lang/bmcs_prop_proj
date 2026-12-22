function yhat = pa_lda_apply(M, X)
% PA_LDA_APPLY  Score every class and take the best one.
Z = (X - M.m)./M.s;
score = zeros(size(Z,1), numel(M.classes));
for k = 1:numel(M.classes)
    mk = M.mu(k,:);
    score(:,k) = Z*M.Si*mk' - 0.5*mk*M.Si*mk' + log(M.prior(k) + eps);
end
[~, i] = max(score, [], 2);
yhat = M.classes(i)';
end
