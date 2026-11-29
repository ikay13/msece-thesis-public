function Ds = rf_subset(D, imgs)
%RF_SUBSET Restrict dataset D to the listed image indices (re-indexed 1..numel(imgs)).
keep = ismember(D.img, imgs);
map = zeros(D.nImg, 1); map(imgs) = 1:numel(imgs);
Ds = D;
Ds.ip = D.ip(keep, :); Ds.Xw = D.Xw(keep, :); Ds.img = map(D.img(keep));
Ds.thRef = D.thRef(keep); Ds.rhoRef = D.rhoRef(keep); Ds.nImg = numel(imgs); Ds.ext0 = D.ext0(imgs, :);
Ds.imgOrig = D.imgOrig(imgs);
end
