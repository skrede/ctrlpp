pkg load control;

1;

% Park and Miller, "Random number generators: good ones are hard to find", Communications of the ACM, 1988.
% Every step is exact in double, so the C++ side draws the same sequence.
function s = lcg(seed, n)
  s = zeros(1, n);
  x = seed;
  for k = 1:n
    x = mod(16807 * x, 2147483647);
    s(k) = x / 2147483647 - 0.5;
  end
end

function [names, values] = add_matrix(names, values, prefix, M)
  for r = 1:2
    for c = 1:2
      names{end + 1} = sprintf('%s_%d%d', prefix, r, c);
      values(end + 1) = M(r, c);
    end
  end
end

A = [0.8 0.1 0; -0.2 0.9 0; 0 0 0.5];
B = [0.5 0; 0.3 0.2; 0 1];
C = [1 0 0; 0 0 1];
D = [0 0.1; 0 0];
K = [0.3 0; 0.1 0.1; 0 0.4];
N = 2000;
u = [lcg(7, N); lcg(11, N)];
e = 0.2 * [lcg(13, N); lcg(17, N)];

y = zeros(2, N);
x = zeros(3, 1);
for k = 1:N
  y(:, k) = C * x + D * u(:, k) + e(:, k);
  x = A * x + B * u(:, k) + K * e(:, k);
end

% SLICOT weighs the SVD of n4sid() the MOESP way, so the C++ side identifies with the MOESP weighting.
[sys, x0, info] = n4sid(iddata(y', u', 1), 3, 's', 10, 'alg', 'Q');

names = {};
values = [];
coefficients = poly(sys.a);
for j = 1:3
  names{end + 1} = sprintf('charpoly_%d', j);
  values(end + 1) = coefficients(j + 1);
end

[names, values] = add_matrix(names, values, 'markov_0', sys.d);
CA_k = sys.c;
for k = 1:5
  [names, values] = add_matrix(names, values, sprintf('markov_%d', k), CA_k * sys.b);
  CA_k = CA_k * sys.a;
end

CA_k = sys.c;
for k = 0:4
  [names, values] = add_matrix(names, values, sprintf('noise_markov_%d', k), CA_k * info.K);
  CA_k = CA_k * sys.a;
end

[names, values] = add_matrix(names, values, 'info_Re', info.Ry);

fprintf('%s\n', strjoin(names, ','));
fprintf('%s\n', strjoin(arrayfun(@(v) sprintf('%.15e', v), values, 'UniformOutput', false), ','));
