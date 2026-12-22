function [acc, C] = pa_confusion_report(ytrue, yhat, names, titleStr)
% PA_CONFUSION_REPORT  Accuracy and a printed confusion matrix.
k = numel(names);
C = zeros(k);
for a = 1:k
    for b = 1:k
        C(a,b) = sum(ytrue == a & yhat == b);
    end
end
acc = sum(diag(C))/max(1,sum(C(:)));
fprintf('\n%s   accuracy = %.1f %%\n', titleStr, 100*acc);
fprintf('%-12s', 'true \ said');
fprintf('%-12s', names{:}); fprintf('\n');
for a = 1:k
    fprintf('%-12s', names{a});
    fprintf('%-12d', C(a,:)); fprintf('\n');
end
end
