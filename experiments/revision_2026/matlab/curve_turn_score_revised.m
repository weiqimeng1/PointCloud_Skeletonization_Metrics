% Modification history:
% 2026-11-21 Qingmeng Wen <wen1@cardiff.ac.uk>: Separate directed path turns from unsigned PCA tangents; vectorize angle evaluation.
function [score, valid] = curve_turn_score_revised(chain)
% Caller must resample each maximal degree-two chain at a fixed arc-length step.
% Endpoints and joints are not scored. Closed-cycle handling is in the Python runner.
% Native MATLAB execution has not yet been verified on this host.
incoming = chain(2:end-1,:) - chain(1:end-2,:);
outgoing = chain(3:end,:) - chain(2:end-1,:);
denominator = vecnorm(incoming,2,2).*vecnorm(outgoing,2,2);
valid = denominator > 1e-12;
score = nan(size(denominator));
cosine = sum(incoming(valid,:).*outgoing(valid,:),2)./denominator(valid);
score(valid) = 1 - acos(max(-1,min(1,cosine)))/pi;
end
