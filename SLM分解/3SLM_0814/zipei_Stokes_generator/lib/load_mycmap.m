% TODO
% Author: Jacopo Antonello <jacopo@antonello.org>
function [tmp] = load_mycmap(in_file)
tmp = load(in_file);
names = fieldnames(tmp);
tmp = tmp.(names{1});
end
