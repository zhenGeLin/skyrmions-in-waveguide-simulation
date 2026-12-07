function [] = allclose(a, b)
assert(norm(a(:) - b(:)) < 1e-10);
end
