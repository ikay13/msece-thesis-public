function [Ds, imgsKept] = rf_subset_points(D, keep, minPts)
%RF_SUBSET_POINTS Keep only the flagged corners; drop images left with fewer than minPts corners.
cnt = accumarray(D.img(keep), 1, [D.nImg 1]);
imgsKept = find(cnt >= minPts);
keep = keep & ismember(D.img, imgsKept);
map = zeros(D.nImg, 1); map(imgsKept) = 1:numel(imgsKept);
Ds = D;
Ds.ip = D.ip(keep, :); Ds.Xw = D.Xw(keep, :); Ds.img = map(D.img(keep));
Ds.thRef = D.thRef(keep); Ds.rhoRef = D.rhoRef(keep); Ds.nImg = numel(imgsKept);
Ds.ext0 = D.ext0(imgsKept, :); Ds.imgOrig = D.imgOrig(imgsKept);
end
