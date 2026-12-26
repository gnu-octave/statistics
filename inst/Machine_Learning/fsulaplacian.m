## Copyright (C) 2026 Andreas Bertsatos <abertsatos@biol.uoa.gr>
##
## This file is part of the statistics package for GNU Octave.
##
## This program is free software; you can redistribute it and/or modify it under
## the terms of the GNU General Public License as published by the Free Software
## Foundation; either version 3 of the License, or (at your option) any later
## version.
##
## This program is distributed in the hope that it will be useful, but WITHOUT
## ANY WARRANTY; without even the implied warranty of MERCHANTABILITY or
## FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for
## more details.
##
## You should have received a copy of the GNU General Public License along with
## this program; if not, see <http://www.gnu.org/licenses/>.

## -*- texinfo -*-
## @deftypefn  {statistics} {@var{idx} =} fsulaplacian (@var{X})
## @deftypefnx {statistics} {@var{idx} =} fsulaplacian (@var{X}, @var{name}, @var{value})
## @deftypefnx {statistics} {[@var{idx}, @var{scores}] =} fsulaplacian (@dots{})
##
## Rank features for unsupervised learning by their Laplacian scores.
##
## @code{@var{idx} = fsulaplacian (@var{X})} ranks the features, the columns
## of the matrix @var{X}, by how well they keep the local structure of the
## observations, its rows: a feature ranks high when observations close to
## each other have close values of it.  @var{idx} is a row vector of column
## indices, from the most important feature to the least; features of equal
## score keep their order.  @var{X} is a real matrix of type double or single,
## and a row holding a NaN value is left out; at least one row must remain.
##
## @code{[@var{idx}, @var{scores}] = fsulaplacian (@dots{})} also returns the
## score of each feature, a row vector of the type of @var{X} in the order of
## the columns, so that @code{@var{scores}(@var{idx})} is in decreasing order.
## A larger score marks a more important feature.  A constant feature scores 0.
##
## The observations are the nodes of a similarity graph.  Each is joined to
## its @var{k} nearest neighbors, and to every other observation as near as
## the @var{k}th, by distance in @var{X}, two observations being joined when
## either is a neighbor of the other; each is also joined to itself.  An edge
## between observations at distance @math{d} has weight
## @math{S = exp (-(d / sigma)^2)}, @math{sigma} being the kernel scale, so an
## observation's edge to itself has weight 1, and observations not joined have
## similarity 0.  With @math{D} the diagonal matrix of the row sums of
## @math{S}, each feature @math{x} is centered on its mean weighted by
## @math{D}, and its score is @math{x' S x / x' D x}.  He, Cai and Niyogi
## define the Laplacian score as @math{1} minus this score, so the ranking is
## theirs, from their smallest Laplacian score.
##
## The following @qcode{Name-Value} pairs are supported:
##
## @multitable @columnfractions 0.3 0.7
## @headitem @var{Name} @tab @var{Value}
##
## @item @qcode{'Distance'} @tab The distance between observations:
## @qcode{'euclidean'}, the default, @qcode{'seuclidean'},
## @qcode{'mahalanobis'}, @qcode{'cityblock'}, @qcode{'minkowski'},
## @qcode{'chebychev'}, @qcode{'cosine'}, @qcode{'correlation'},
## @qcode{'hamming'}, @qcode{'jaccard'} or @qcode{'spearman'}, as computed by
## @code{pdist2}, or a function handle @code{@var{D2} = distfun (@var{ZI},
## @var{ZJ})} returning the distances from the row @var{ZI} to each row of
## @var{ZJ}.
##
## @item @qcode{'P'} @tab The exponent of the @qcode{'minkowski'} distance, a
## positive scalar.  The default is 2.
##
## @item @qcode{'Cov'} @tab The covariance matrix of the @qcode{'mahalanobis'}
## distance, positive definite.  The default is the covariance of the rows of
## @var{X} without NaN values.
##
## @item @qcode{'Scale'} @tab The scale of each feature for the
## @qcode{'seuclidean'} distance, a vector of nonnegative values.  The default
## is the standard deviation of each column of @var{X}, its NaN values left
## out.
##
## @item @qcode{'NumNeighbors'} @tab The number of nearest neighbors @var{k},
## a positive integer.  The default is @code{ceil (log (@var{n}))} for
## @var{n} observations; more than @var{n} - 1 joins every observation.
##
## @item @qcode{'KernelScale'} @tab The kernel scale @math{sigma}, a positive
## scalar, or @qcode{'auto'} for the median distance between observations,
## taken over a random thousand of them when there are more.
## @qcode{'auto'} takes the @qcode{'euclidean'} or @qcode{'seuclidean'}
## distance only.  The default is 1.
##
## @item @qcode{'Similarity'} @tab A symmetric @var{n}-by-@var{n} matrix of
## similarities between the observations, full or sparse, used as given in
## place of the graph, without the edges of each observation to itself unless
## it holds them.  No other option may be given with it, and @var{X} may then
## hold no NaN value.
## @end multitable
##
## The option names are not case sensitive but must be given in full.
##
## MATLAB builds the same graph, though its documentation states neither the
## edges of each observation to itself nor the rounding of the number of
## neighbors; both are as measured on R2024a.  For @qcode{'auto'}, R2024a
## documents a heuristic that subsamples and varies from one call to the
## next, so no value of it is matched.
##
## Reference: X. He, D. Cai and P. Niyogi, "Laplacian Score for Feature
## Selection", Advances in Neural Information Processing Systems 18, 2005.
##
## @seealso{fscmrmr, fsrmrmr, relieff, sequentialfs, spectralcluster}
## @end deftypefn

function [idx, scores] = fsulaplacian (X, varargin)

  if (nargin < 1)
    print_usage ();
  endif

  optNames = {'Distance', 'P', 'Cov', 'Scale', 'NumNeighbors', ...
              'KernelScale', 'Similarity'};
  if (mod (numel (varargin), 2) != 0)
    error ("fsulaplacian: optional arguments must be Name-Value pairs.");
  endif
  given = false (1, numel (optNames));
  for k = 1:2:numel (varargin)
    if (! (ischar (varargin{k}) && any (strcmpi (varargin{k}, optNames))))
      if (ischar (varargin{k}))
        error ("fsulaplacian: unknown parameter name '%s'.", varargin{k});
      endif
      error ("fsulaplacian: optional arguments must be Name-Value pairs.");
    endif
    given |= strcmpi (varargin{k}, optNames);
  endfor
  dfValues = {'euclidean', [], [], [], [], 1, []};
  [Distance, Pexp, Cov, Scale, NumNeighbors, KernelScale, Similarity] = ...
                   parsePairedArguments (optNames, dfValues, varargin);

  if (! (isfloat (X) && isreal (X) && ismatrix (X) && ! isempty (X)))
    error (strcat ("fsulaplacian: X must be a nonempty real matrix of", ...
                   " type double or single."));
  endif
  cls = class (X);
  X = double (X);
  p = columns (X);
  known = ! any (isnan (X), 2);

  if (given(7))
    ## A given similarity matrix replaces the graph
    if (any (given(1:6)))
      error (strcat ("fsulaplacian: 'Similarity' cannot be given with", ...
                     " other options."));
    endif
    if (! all (known))
      error (strcat ("fsulaplacian: X must hold no NaN value when", ...
                     " 'Similarity' is given."));
    endif
    n = rows (X);
    if (! (isfloat (Similarity) && isreal (Similarity)
           && isequal (size (Similarity), [n, n])))
      error (strcat ("fsulaplacian: 'Similarity' must be a real square", ...
                     " matrix with one row per observation."));
    endif
    if (! issymmetric (Similarity))
      error ("fsulaplacian: 'Similarity' must be symmetric.");
    endif
    S = double (Similarity);

  else
    ## The distance and its parameter
    metrics = {'euclidean', 'seuclidean', 'mahalanobis', 'cityblock', ...
               'minkowski', 'chebychev', 'cosine', 'correlation', ...
               'hamming', 'jaccard', 'spearman'};
    if (ischar (Distance) && isrow (Distance))
      if (! any (strcmpi (Distance, metrics)))
        error ("fsulaplacian: unknown distance '%s'.", Distance);
      endif
      Distance = lower (Distance);
    elseif (! is_function_handle (Distance))
      error (strcat ("fsulaplacian: 'Distance' must be a distance name or", ...
                     " a function handle."));
    endif
    if (given(2) && ! strcmp (Distance, 'minkowski'))
      error ("fsulaplacian: 'P' applies to the 'minkowski' distance only.");
    endif
    if (given(3) && ! strcmp (Distance, 'mahalanobis'))
      error (strcat ("fsulaplacian: 'Cov' applies to the 'mahalanobis'", ...
                     " distance only."));
    endif
    if (given(4) && ! strcmp (Distance, 'seuclidean'))
      error (strcat ("fsulaplacian: 'Scale' applies to the 'seuclidean'", ...
                     " distance only."));
    endif
    if (isempty (Pexp))
      Pexp = 2;
    elseif (! (isnumeric (Pexp) && isreal (Pexp) && isscalar (Pexp)
               && Pexp > 0))
      error ("fsulaplacian: 'P' must be a positive scalar.");
    endif
    if (isempty (Cov))
      Cov = cov (X, 'omitrows');
    elseif (! (isnumeric (Cov) && isreal (Cov) && isequal (size (Cov), [p, p])
               && issymmetric (Cov) && nthargout (2, @chol, Cov) == 0))
      error (strcat ("fsulaplacian: 'Cov' must be a positive definite", ...
                     " matrix with one row per feature."));
    endif
    if (isempty (Scale))
      Scale = std (X, 'omitnan');
    elseif (! (isnumeric (Scale) && isreal (Scale) && isvector (Scale)
               && numel (Scale) == p && all (Scale >= 0)))
      error (strcat ("fsulaplacian: 'Scale' must be a nonnegative vector", ...
                     " with one value per feature."));
    endif

    ## The observations used, their number of neighbors and the kernel scale
    X = X(known,:);
    n = rows (X);
    if (n == 0)
      error (strcat ("fsulaplacian: X is empty after rows with NaN", ...
                     " values are removed."));
    endif
    if (isempty (NumNeighbors))
      NumNeighbors = ceil (log (n));
    elseif (! (isnumeric (NumNeighbors) && isreal (NumNeighbors)
               && isscalar (NumNeighbors) && NumNeighbors >= 1
               && NumNeighbors == fix (NumNeighbors)))
      error ("fsulaplacian: 'NumNeighbors' must be a positive integer.");
    endif
    if (ischar (KernelScale) && isrow (KernelScale)
        && strcmpi (KernelScale, 'auto'))
      if (strcmp (Distance, 'euclidean'))
        KernelScale = autoKernelScale (X);
      elseif (strcmp (Distance, 'seuclidean'))
        sc = Scale(:)' > 0;
        KernelScale = autoKernelScale (X(:,sc) ./ Scale(sc)(:)');
      else
        error (strcat ("fsulaplacian: 'KernelScale' 'auto' takes the", ...
                       " 'euclidean' or 'seuclidean' distance only."));
      endif
    elseif (! (isnumeric (KernelScale) && isreal (KernelScale)
               && isscalar (KernelScale) && KernelScale > 0
               && isfinite (KernelScale)))
      error (strcat ("fsulaplacian: 'KernelScale' must be a positive", ...
                     " scalar or 'auto'."));
    endif

    ## Pairwise distances
    if (strcmp (Distance, 'minkowski'))
      Dm = pdist2 (X, X, Distance, Pexp);
    elseif (strcmp (Distance, 'mahalanobis'))
      Dm = pdist2 (X, X, Distance, Cov);
    elseif (strcmp (Distance, 'seuclidean'))
      Dm = pdist2 (X, X, Distance, Scale(:)');
    else
      Dm = pdist2 (X, X, Distance);
    endif

    ## Each observation joined to its k nearest neighbors, every one as near
    ## as the kth among them, and the neighbors joined back; and to itself
    k = min (NumNeighbors, n - 1);
    A = false (n);
    for i = 1:n
      if (k < 1)
        break;
      endif
      d = Dm(i,:);
      d(i) = Inf;
      sd = sort (d);
      A(i,:) = d <= sd(k);
    endfor
    A |= A';
    S = zeros (n);
    S(A) = exp (-(Dm(A) / KernelScale) .^ 2);
    S(1:n+1:end) = 1;
  endif

  ## The score of each feature, centered on its mean weighted by the degrees
  deg = full (sum (S, 2));
  scores = zeros (1, p);
  for r = 1:p
    x = X(:,r);
    if (isempty (x) || all (x == x(1)) || ! (sum (deg) > 0))
      continue;
    endif
    x -= (x' * deg) / sum (deg);
    den = x' * (deg .* x);
    if (den > 0)
      scores(r) = full (x' * S * x) / den;
    endif
  endfor

  scores = cast (scores, cls);
  [~, idx] = sort (scores, 'descend');

endfunction

## Test output: the graph, measured on R2024a
%!shared X13, X12, Xg
%! X13 = [(1:13)', mod((1:13)' * 5, 13), ((1:13)' - 7) .^ 2, cos((1:13)')];
%! X12 = X13(1:12,:);
%! Xg = [repmat((0:3)', 2, 1), repelem([0; 1], 4)];
%!test  # ceil (log (13)) neighbors, 3
%! [idx, s] = fsulaplacian (X13, 'KernelScale', 10);
%! assert_equal (idx, [3, 2, 1, 4]);
%! assert_equal (s, [0.457013926063557, 0.547831481876728, ...
%!                   0.940861807749087, 0.446223239882998], 1e-14);
%! assert_equal (nthargout (2, @fsulaplacian, X13, 'KernelScale', 10, ...
%!                          'NumNeighbors', 3), s);
%!test  # ceil (log (12)) is 3, not the rounded 2
%! [~, s] = fsulaplacian (X12, 'KernelScale', 10);
%! assert_equal (s, [0.421239547118083, 0.517715449246608, ...
%!                   0.921902892839717, 0.380931017814482], 1e-14);
%!test
%! [~, s] = fsulaplacian (X12, 'KernelScale', 10, 'NumNeighbors', 2);
%! assert_equal (s, [0.521728600809948, 0.566971391167696, ...
%!                   0.934228645616110, 0.450117848489401], 1e-14);
%!test
%! [~, s] = fsulaplacian (X13, 'KernelScale', 10, 'NumNeighbors', 2);
%! assert_equal (s, [0.552013675103539, 0.591217161468099, ...
%!                   0.948784717350331, 0.493199835667918], 1e-14);
%!test  # one neighbor, joined both ways
%! [idx, s] = fsulaplacian (X13, 'KernelScale', 10, 'NumNeighbors', 1);
%! assert_equal (idx, [3, 2, 4, 1]);
%! assert_equal (s, [0.535645312429262, 0.784832639522224, ...
%!                   0.976913041599013, 0.594030151029698], 1e-14);
%!test  # every observation joined
%! [~, s] = fsulaplacian (X13, 'KernelScale', 10, 'NumNeighbors', 12);
%! assert_equal (s, [0.362270700946922, 0.321817790733651, ...
%!                   0.850602602313727, 0.263097695717508], 1e-14);
%!test  # two observations: each joined to itself, (1 - w) / (1 + w)
%! [~, s] = fsulaplacian (X13(1:2,:), 'KernelScale', 10);
%! assert_equal (s, 0.628887698070296 * ones (1, 4), 1e-14);
%!test
%! [idx, s] = fsulaplacian (X13(1:3,:), 'KernelScale', 10);
%! assert_equal (idx, [1, 3, 4, 2]);
%! assert_equal (s, [0.790363225056212, 0.536004265510867, ...
%!                   0.789566233490437, 0.784485847283204], 1e-14);
%!test
%! [~, s] = fsulaplacian (X13(1:3,:), 'KernelScale', 10, 'NumNeighbors', 1);
%! assert_equal (s, [0.813237791107076, 0.536545289092170, ...
%!                   0.812344418008565, 0.806749043108182], 1e-14);
%!test  # every observation as near as the kth neighbor is joined
%! [idx, s] = fsulaplacian (Xg, 'KernelScale', 2, 'NumNeighbors', 1);
%! assert_equal (idx, [1, 2]);
%! assert_equal (s, [0.822696367160482, 0.471462323910431], 1e-14);
%!test
%! [~, s] = fsulaplacian (Xg, 'KernelScale', 2);
%! assert_equal (s, [0.781033300578030, 0.220307456301842], 1e-14);

## The kernel scale and the distance, measured on R2024a
%!test  # the default scale 1
%! [idx, s] = fsulaplacian (X13);
%! assert_equal (idx, [3, 1, 2, 4]);
%! assert_equal (s, [0.999999985369973, 0.999999967082968, ...
%!                   0.999999999999959, 0.999999875288080], 1e-14);
%!test
%! [~, s] = fsulaplacian (X12);
%! assert_equal (s, [0.999999981379965, 0.999999958105597, ...
%!                   0.999999999999945, 0.999999856820447], 1e-14);
%!test
%! [~, s] = fsulaplacian (X13, 'KernelScale', 5);
%! assert_equal (s, [0.870185317618788, 0.834437957708111, ...
%!                   0.987231874622387, 0.654358963386032], 1e-14);
%!test  # cityblock distances too long for scale 1
%! [idx, s] = fsulaplacian (X13, 'Distance', 'cityblock');
%! assert_equal (idx, [1, 2, 3, 4]);
%! assert_equal (s, ones (1, 4), 1e-14);
%!test  # 'auto' is the median distance between observations
%! assert_equal (nthargout (2, @fsulaplacian, X13, 'KernelScale', 'auto'), ...
%!               nthargout (2, @fsulaplacian, X13, 'KernelScale', ...
%!                          median (pdist (X13))));
%!test  # and with 'seuclidean' the median of those distances
%! D = pdist (X13, 'seuclidean');
%! assert_equal (nthargout (2, @fsulaplacian, X13, 'Distance', 'seuclidean', ...
%!                          'KernelScale', 'auto'), ...
%!               nthargout (2, @fsulaplacian, X13, 'Distance', 'seuclidean', ...
%!                          'KernelScale', median (D)), 1e-14);
%!test  # a distance as a function handle
%! fh = @(zi, zj) sqrt (sum ((zj - zi) .^ 2, 2));
%! assert_equal (nthargout (2, @fsulaplacian, X13, 'Distance', fh, ...
%!                          'KernelScale', 10), ...
%!               nthargout (2, @fsulaplacian, X13, 'KernelScale', 10), 1e-14);
%!test  # the parameter of a distance
%! s1 = nthargout (2, @fsulaplacian, X13, 'Distance', 'minkowski', 'P', 1, ...
%!                 'KernelScale', 10);
%! s2 = nthargout (2, @fsulaplacian, X13, 'Distance', 'cityblock', ...
%!                 'KernelScale', 10);
%! assert_equal (s1, s2, 1e-14);
%! s1 = nthargout (2, @fsulaplacian, X13, 'Distance', 'mahalanobis', ...
%!                 'Cov', eye (4), 'KernelScale', 10);
%! assert_equal (s1, nthargout (2, @fsulaplacian, X13, 'KernelScale', 10), ...
%!               1e-14);
%! s1 = nthargout (2, @fsulaplacian, X13, 'Distance', 'seuclidean', ...
%!                 'Scale', ones (1, 4), 'KernelScale', 10);
%! assert_equal (s1, nthargout (2, @fsulaplacian, X13, 'KernelScale', 10), ...
%!               1e-14);

## A given similarity matrix, measured on R2024a
%!test
%! S = exp (-(squareform (pdist (X13)) / 10) .^ 2);
%! [idx, s] = fsulaplacian (X13, 'Similarity', S);
%! assert_equal (idx, [3, 1, 2, 4]);
%! assert_equal (s, [0.362270700946922, 0.321817790733651, ...
%!                   0.850602602313727, 0.263097695717508], 1e-14);
%! s2 = nthargout (2, @fsulaplacian, X13, 'Similarity', sparse (S));
%! assert_equal (s2, s, 1e-14);
%!test  # an observation joined to none
%! S = exp (-(squareform (pdist (X13)) / 10) .^ 2);
%! S(1,:) = 0;
%! S(:,1) = 0;
%! [~, s] = fsulaplacian (X13, 'Similarity', S);
%! assert_equal (s, [0.340757804764425, 0.324553244846533, ...
%!                   0.806278514074808, 0.247493494391798], 1e-14);

## Features and observations, measured on R2024a
%!test  # a constant feature scores 0
%! [idx, s] = fsulaplacian ([X13, 5 * ones(13, 1)]);
%! assert_equal (idx, [3, 1, 2, 4, 5]);
%! assert_equal (s(5), 0);
%!test  # equal scores keep the order of the columns
%! [idx, s] = fsulaplacian ([X13(:,[2, 1]), X13(:,1)]);
%! assert_equal (idx, [2, 3, 1]);
%! assert_equal (s, [0.999999981524409, 0.999999991700698, ...
%!                   0.999999991700698], 1e-14);
%!test  # a row with a NaN value is left out
%! Xn = X13;
%! Xn(4,2) = NaN;
%! [~, s] = fsulaplacian (Xn);
%! assert_equal (s, [0.999999984541858, 0.999999966885859, ...
%!                   0.999999999999959, 0.999999864929256], 1e-14);
%! assert_equal (s, nthargout (2, @fsulaplacian, X13([1:3, 5:13],:)));
## Single precision and data with few or no usable rows
%!test  # single data gives single scores
%! [~, s] = fsulaplacian (single (X13), 'KernelScale', 10);
%! assert_equal (class (s), 'single');
%! assert_equal (s, single ([0.45701390504837, 0.54783147573471, ...
%!                           0.94086182117462, 0.44622325897217]), 1e-6);
%!test  # single data with a given similarity matrix, full or sparse
%! S = exp (-(squareform (pdist (X13)) / 10) .^ 2);
%! [~, s] = fsulaplacian (single (X13), 'Similarity', S);
%! assert_equal (class (s), 'single');
%! assert_equal (s, single ([0.362270713, 0.321817786, ...
%!                           0.850602627, 0.263097703]), 1e-6);
%! [~, r] = fsulaplacian (single (X13), 'Similarity', sparse (S));
%! assert_equal (r, s, 1e-6);
%!test  # a single option leaves double data double
%! [~, s] = fsulaplacian (X13, 'KernelScale', single (10));
%! assert_equal (class (s), 'double');
%! assert_equal (s, [0.457013938536843, 0.547831481804042, ...
%!                   0.940861806583231, 0.446223237875537], 1e-6);
%!test  # 'auto' takes single data
%! Xs = single (X13);
%! [~, s] = fsulaplacian (Xs, 'KernelScale', 'auto');
%! [~, r] = fsulaplacian (Xs, 'KernelScale', median (pdist (Xs)));
%! assert_equal (class (s), 'single');
%! assert_equal (s, r, 1e-6);
%!test  # large single data does not overflow
%! [idx, s] = fsulaplacian (single (X13 * 1e20), 'KernelScale', 1e21);
%! assert_equal (idx, [3, 2, 1, 4]);
%! assert_equal (s, single ([0.45701390504837, 0.54783147573471, ...
%!                           0.94086182117462, 0.44622325897217]), 1e-6);
%!test  # equal single scores keep the order of the columns
%! [idx, s] = fsulaplacian (single (X13(1:2,:)), 'KernelScale', 10);
%! assert_equal (idx, [1, 2, 3, 4]);
%! assert_equal (s, single (0.628887698070296 * ones (1, 4)), 1e-6);
%!test  # one single observation scores single zeros
%! [~, s] = fsulaplacian (single (X13(1,:)));
%! assert_equal (s, single ([0, 0, 0, 0]));
%!test  # one usable row is enough
%! [idx, s] = fsulaplacian ([1, 2; NaN, 3]);
%! assert_equal (idx, [1, 2]);
%! assert_equal (s, [0, 0]);

## Test input validation
%!error<Invalid call to fsulaplacian> fsulaplacian ()
%!error<fsulaplacian: optional arguments must be Name-Value pairs.> ...
%! fsulaplacian (ones (3, 2), 'Distance')
%!error<fsulaplacian: optional arguments must be Name-Value pairs.> ...
%! fsulaplacian (ones (3, 2), 1, 2)
%!error<fsulaplacian: unknown parameter name 'Radius'.> ...
%! fsulaplacian (ones (3, 2), 'Radius', 1)
%!error<fsulaplacian: X must be a nonempty real matrix of type double or single.> ...
%! fsulaplacian (int8 (ones (3, 2)))
%!error<fsulaplacian: X must be a nonempty real matrix of type double or single.> ...
%! fsulaplacian ([])
%!error<fsulaplacian: X is empty after rows with NaN values are removed.> ...
%! fsulaplacian (NaN (3, 2))
%!error<fsulaplacian: 'Similarity' cannot be given with other options.> ...
%! fsulaplacian (ones (3, 2), 'Similarity', eye (3), 'NumNeighbors', 2)
%!error<fsulaplacian: X must hold no NaN value when 'Similarity' is given.> ...
%! fsulaplacian ([1, 2; NaN, 3; 4, 5], 'Similarity', eye (3))
%!error<fsulaplacian: 'Similarity' must be a real square matrix with one row per observation.> ...
%! fsulaplacian (ones (3, 2), 'Similarity', eye (2))
%!error<fsulaplacian: 'Similarity' must be symmetric.> ...
%! fsulaplacian (ones (3, 2), 'Similarity', [1, 0, 0; 1, 1, 0; 0, 0, 1])
%!error<fsulaplacian: unknown distance 'taxicab'.> ...
%! fsulaplacian (ones (3, 2), 'Distance', 'taxicab')
%!error<fsulaplacian: 'Distance' must be a distance name or a function handle.> ...
%! fsulaplacian (ones (3, 2), 'Distance', 1)
%!error<fsulaplacian: 'P' applies to the 'minkowski' distance only.> ...
%! fsulaplacian (ones (3, 2), 'P', 3)
%!error<fsulaplacian: 'Cov' applies to the 'mahalanobis' distance only.> ...
%! fsulaplacian (ones (3, 2), 'Cov', eye (2))
%!error<fsulaplacian: 'Scale' applies to the 'seuclidean' distance only.> ...
%! fsulaplacian (ones (3, 2), 'Scale', [1, 1])
%!error<fsulaplacian: 'P' must be a positive scalar.> ...
%! fsulaplacian (ones (3, 2), 'Distance', 'minkowski', 'P', 0)
%!error<fsulaplacian: 'Cov' must be a positive definite matrix with one row per feature.> ...
%! fsulaplacian (ones (3, 2), 'Distance', 'mahalanobis', 'Cov', [1, 2; 2, 1])
%!error<fsulaplacian: 'Scale' must be a nonnegative vector with one value per feature.> ...
%! fsulaplacian (ones (3, 2), 'Distance', 'seuclidean', 'Scale', [1, -1])
%!error<fsulaplacian: 'NumNeighbors' must be a positive integer.> ...
%! fsulaplacian (ones (3, 2), 'NumNeighbors', 2.5)
%!error<fsulaplacian: 'NumNeighbors' must be a positive integer.> ...
%! fsulaplacian (ones (3, 2), 'NumNeighbors', 0)
%!error<fsulaplacian: 'KernelScale' 'auto' takes the 'euclidean' or 'seuclidean' distance only.> ...
%! fsulaplacian (ones (3, 2), 'Distance', 'cityblock', 'KernelScale', 'auto')
%!error<fsulaplacian: 'KernelScale' must be a positive scalar or 'auto'.> ...
%! fsulaplacian (ones (3, 2), 'KernelScale', 0)
%!error<fsulaplacian: 'KernelScale' must be a positive scalar or 'auto'.> ...
%! fsulaplacian (ones (3, 2), 'KernelScale', 'other')
