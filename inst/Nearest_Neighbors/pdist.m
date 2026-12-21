## Copyright (C) 2008 Francesco Potortì <pot@gnu.org>
## Copyright (C) 2024 Andreas Bertsatos <abertsatos@biol.uoa.gr>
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
## @deftypefn  {statistics} {@var{D} =} pdist (@var{X})
## @deftypefnx {statistics} {@var{D} =} pdist (@var{X}, @var{Distance})
## @deftypefnx {statistics} {@var{D} =} pdist (@var{X}, @var{Distance}, @var{DistParameter})
##
## Return the distance between any two rows in @var{X}.
##
## @code{@var{D} = pdist (@var{X})} calculates the euclidean distance between
## pairs of observations in @var{X}.  @var{X} must be an @math{M*P} numeric
## matrix representing @math{M} points in @math{P}-dimensional space.  This
## function computes the pairwise distances returned in @var{D} as an
## @math{M*(M-1)/2} row vector.  Use @code{@var{Z} = squareform (@var{D})} to
## convert the row vector @var{D} into a an @math{M*M} symmetric matrix @var{Z},
## where @qcode{@var{Z}(i,j)} corresponds to the pairwise distance between
## points @qcode{i} and @qcode{j}.
##
## @code{@var{D} = pdist (@var{X}, @var{Distance})} returns the
## distance between pairs of observations in @var{X} using the metric specified
## by @var{Distance}, which can be any of the following options.
##
## @multitable @columnfractions 0.23 0.65
## @item @qcode{'euclidean'} @tab Euclidean distance.
## @item @qcode{'fasteuclidean'} @tab Euclidean distance computed with an
## alternative algorithm which may be faster but might reduce accuracy.
## @item @qcode{'squaredeuclidean'} @tab Squared Euclidean distance.
## @item @qcode{'fastsquaredeuclidean'} @tab Euclidean distance computed
## with an alternative algorithm which may be faster but might reduce accuracy.
## @item @qcode{'seuclidean'} @tab standardized Euclidean distance.  Each
## coordinate difference between rows in @var{X} is scaled by dividing by the
## corresponding element of the standard deviation computed from @var{X}.  A
## different scaling vector can be specified with the subsequent
## @var{DistParameter} input argument.
## @item @qcode{'mahalanobis'} @tab Mahalanobis distance, computed using a
## positive definite covariance matrix.  A different covariance matrix can be
## specified with the subsequent @var{DistParameter} input argument.
## @item @qcode{'cityblock'} @tab City block distance.
## @item @qcode{'minkowski'} @tab Minkowski distance.  The default exponent
## is 2.  A different exponent can be specified with the subsequent
## @var{DistParameter} input argument.  An exponent of @code{Inf} gives the
## Chebychev distance.
## @item @qcode{'chebychev'} @tab Chebychev distance (maximum coordinate
## difference).  A difference of @code{Inf - Inf} is @code{NaN}, and so is the
## distance, as for every other metric; MATLAB passes over it.
## @item @qcode{'cosine'} @tab One minus the cosine of the included angle
## between points (treated as vectors).
## @item @qcode{'correlation'} @tab One minus the sample linear correlation
## between observations (treated as sequences of values).
## @item @qcode{'hamming'} @tab Hamming distance, which is the percentage
## of coordinates that differ.
## @item @qcode{'jaccard'} @tab One minus the Jaccard coefficient, which is
## the percentage of nonzero coordinates that differ.
## @item @qcode{'spearman'} @tab One minus the sample Spearman's rank
## correlation between observations (treated as sequences of values).
## @item @var{@@distfun} @tab Custom distance function handle.  A distance
## function of the form @code{function @var{D2} = distfun (@var{XI}, @var{YI})},
## where @var{XI} is a @math{1*P} vector containing a single observation in
## @math{P}-dimensional space, @var{YI} is an @math{N*P} matrix containing an
## arbitrary number of observations in the same @math{P}-dimensional space, and
## @var{D2} is an @math{N*1} vector of distances, where @qcode{@var{D2}(k)} is
## the distance between observations @var{XI} and @qcode{@var{YI}(k,:)}.
## @end multitable
##
## @code{@var{D} = pdist (@var{X}, @var{Distance}, @var{DistParameter})}
## returns the distance using the metric specified by @var{Distance} and
## @var{DistParameter}.  The latter one can only be specified when the selected
## @var{Distance} is @qcode{'seuclidean'}, @qcode{'minkowski'}, and
## @qcode{'mahalanobis'}.
##
## For the named metrics, @var{D} is single when @var{X} is single and double
## otherwise.  Integers are converted to double.  For a custom distance
## function, @var{X} is passed on as it is.
##
## @seealso{pdist2, squareform, linkage}
## @end deftypefn

function D = pdist (X, varargin)

  ## Check input data
  if (nargin < 1)
    error ("pdist: too few input arguments.");
  endif
  if (! isnumeric (X) || isempty (X))
    error ("pdist: X must be a nonempty numeric matrix.");
  endif
  if (ndims (X) != 2)
    error ("pdist: X must be a two-dimensional matrix.");
  endif
  if (rows (X) < 2)
    D = zeros (1, 0);
    if (isa (X, 'single'))
      D = single (D);
    endif
    return;
  endif

  ## Add default values
  Distance = 'euclidean';   # Distance metric
  DistParameter = [];       # Distance parameter

  ## Parse additional Distance metric and Distance parameter (if available)
  DMs = {'euclidean', 'squaredeuclidean', 'seuclidean', ...
         'fasteuclidean', 'fastsquaredeuclidean', ...
         'chebychev', 'cityblock', 'cosine', 'correlation', ...
         'mahalanobis', 'minkowski', 'hamming', 'jaccard', 'spearman'};
  if (numel (varargin) > 0)
    if (any (strcmpi (DMs, varargin{1})))
      Distance = tolower (varargin{1});
    elseif (is_function_handle (varargin{1}))
      Distance = varargin{1};
    else
      error ("pdist: invalid value for Distance input argument.");
    endif
  endif
  if (numel (varargin) > 1)
    if (isnumeric (varargin{2}))
      DistParameter = varargin{2};
    else
      error ("pdist: invalid value for DistParameter input argument.");
    endif
  endif

  ## A Minkowski exponent of Inf is the Chebyshev distance, its limit.  The
  ## Minkowski formula itself would raise every difference to Inf and back.
  if (strcmp (Distance, 'minkowski') && isscalar (DistParameter)
                                     && DistParameter == Inf)
    Distance = 'chebychev';
  endif

  ## The named metrics are computed in the class of the result, as integers
  ## would saturate
  if (ischar (Distance))
    if (! isfloat (X))
      X = double (X);
    endif
    DistParameter = cast (DistParameter, class (X));
  endif

  ## FAST PATH: Optimization for fast Euclidean algorithm
  fast_algs = {'fasteuclidean', 'fastsquaredeuclidean'};
  if (ischar (Distance) && ismember (Distance, fast_algs))
    D = vec (tril (pdist2 (X, X, Distance), -1, 'pack'), 2);
    return;
  endif

  ## Calculate selected distance
  N = rows (X);

  ## Handle a function handle (always row-by-row)
  if (is_function_handle (Distance))
    D2 = [];
    try
      D2 = Distance(X(1,:), X([2:end],:));
    catch ME
      error ("pdist: invalid function handle for distance metric.");
    end_try_catch
    Xrows = N - 1;
    if (! isequal (size (D2), [Xrows, 1]))
      error ("pdist: custom distance function produces wrong output size.");
    endif
    num_pairs = N * (N - 1) / 2;
    D = zeros (1, num_pairs);
    if (isa (D2, 'single'))
      D = single (D);
    endif
    id_beg = 1;
    for r = 1:Xrows
      id_end = id_beg + (N - r) - 1;
      D(id_beg:id_end) = feval (Distance, X(r,:), X([r+1:end],:));
      id_beg = id_end + 1;
    endfor
    return;
  endif

  ## Threshold for switching between vectorized and blocked computation
  N_threshold = 1000;

  ## For small N: use original vectorized implementation (fast, O(N^2) memory)
  if (N < N_threshold)
    order = nchoosek (1:N, 2);
    ix = order(:,1);
    iy = order(:,2);

    switch (Distance)
      case 'euclidean'
        D = sqrt (sum ((X(ix,:) - X(iy,:)) .^ 2, 2))';

      case 'squaredeuclidean'
        D = sum ((X(ix,:) - X(iy,:)) .^ 2, 2)';

      case 'seuclidean'
        if (isempty (DistParameter))
          DistParameter = std (X, [], 1);
        else
          if (numel (DistParameter) != columns (X))
            error (strcat ("pdist: DistParameter for standardized", ...
                           " euclidean must be a vector of equal length", ...
                           " to the number of columns in X."));
          endif
          if (any (DistParameter < 0))
            error (strcat ("pdist: DistParameter for standardized", ...
                           " euclidean must be a nonnegative vector."));
          endif
        endif
        DistParameter(DistParameter == 0) = 1;
        D = sqrt (sum (((X(ix,:) - X(iy,:)) ./ DistParameter) .^ 2, 2))';

      case 'mahalanobis'
        if (isempty (DistParameter))
          DistParameter = cov (X(! any (isnan (X), 2),:));
        else
          if (columns (DistParameter) != columns (X))
            error (strcat ("pdist: DistParameter for mahalanobis", ...
                           " distance must be a covariance matrix with", ...
                           " the same number of columns as X."));
          endif
          [~, p] = chol (DistParameter);
          if (p != 0)
            error (strcat ("pdist: covariance matrix for mahalanobis", ...
                           " distance must be symmetric and positive", ...
                           " definite."));
          endif
        endif
        dxx = X(ix,:) - X(iy,:);
        [DP_inv, rc] = inv (DistParameter);
        if (rc < eps)
          warning (sprintf (strcat ("pdist: matrix is close to singular", ...
                   " or badly scaled.\n RCOND = %e. Results may be inaccurate."), rc));
        endif
        D = sqrt (sum ((dxx * DP_inv) .* dxx, 2))';

      case 'cityblock'
        D = sum (abs (X(ix,:) - X(iy,:)), 2)';

      case 'minkowski'
        if (isempty (DistParameter))
          DistParameter = 2;
        else
          if (! (isnumeric (DistParameter) && isscalar (DistParameter)
                                           && DistParameter > 0))
            error (strcat ("pdist: DistParameter for minkowski distance", ...
                           " must be a positive scalar."));
          endif
        endif
        D = (sum (abs (X(ix,:) - X(iy,:)) .^ DistParameter, 2) .^ ...
             (1 / DistParameter))';

      case 'chebychev'
        A = abs (X(ix,:) - X(iy,:));
        D = max (A, [], 2)';
        ## max passes over NaN, so a pair is marked by hand wherever a
        ## coordinate difference is NaN, from a NaN in either row or from
        ## Inf - Inf, as every other metric leaves it.  MATLAB passes over
        ## the second.
        D(any (isnan (A), 2)) = NaN;

      case 'cosine'
        sx = sum (X .^ 2, 2) .^ (-1 / 2);
        D = (1 - sum (X(ix,:) .* X(iy,:), 2) .* sx(ix) .* sx(iy))';
        ## A similarity a rounding step above one would give a negative
        ## distance, which MATLAB never returns.  Only the sign is corrected:
        ## parallel rows still land a rounding step above zero in both
        ## engines.  A NaN compares false and is left alone.
        D(D < 0) = 0;

      case 'correlation'
        mX = mean (X(ix,:), 2);
        mY = mean (X(iy,:), 2);
        xy = sum ((X(ix,:) - mX) .* (X(iy,:) - mY), 2);
        xx = sqrt (sum ((X(ix,:) - mX) .^ 2, 2));
        yy = sqrt (sum ((X(iy,:) - mY) .^ 2, 2));
        D = (1 - xy ./ (xx .* yy))';
        D(D < 0) = 0;

      case 'hamming'
        D = cast (mean (X(ix,:) != X(iy,:), 2)', class (X));

      case 'jaccard'
        nz = (X(ix,:) != 0 | X(iy,:) != 0);
        D = (sum ((X(ix,:) != X(iy,:)) & nz, 2) ./ sum (nz, 2))';
        D = cast (D, class (X));

      case 'spearman'
        rX = zeros (size (X), class (X));
        for i = 1:N
          rX(i,:) = tiedrank (X(i,:));
        endfor
        rM = (columns (X) + 1) / 2;
        xy = sum ((rX(ix,:) - rM) .* (rX(iy,:) - rM), 2);
        xx = sqrt (sum ((rX(ix,:) - rM) .^ 2, 2));
        yy = sqrt (sum ((rX(iy,:) - rM) .^ 2, 2));
        D = (1 - xy ./ (xx .* yy))';
        D(D < 0) = 0;
    endswitch

  ## For large N: one row at a time against every later row (O(N) memory).
  ## Each row's distances are one vectorized step, so the loop runs N - 1
  ## times rather than once per pair; what does not depend on the pair, a
  ## row's centring, norm or ranks, is computed once beforehand.
  else
    num_pairs = N * (N - 1) / 2;
    D = zeros (1, num_pairs, class (X));

    switch (Distance)
      case 'seuclidean'
        if (isempty (DistParameter))
          DistParameter = std (X, [], 1);
        else
          if (numel (DistParameter) != columns (X))
            error (strcat ("pdist: DistParameter for standardized", ...
                           " euclidean must be a vector of equal length", ...
                           " to the number of columns in X."));
          endif
          if (any (DistParameter < 0))
            error (strcat ("pdist: DistParameter for standardized", ...
                           " euclidean must be a nonnegative vector."));
          endif
        endif
        DistParameter(DistParameter == 0) = 1;
      case 'mahalanobis'
        if (isempty (DistParameter))
          DistParameter = cov (X(! any (isnan (X), 2),:));
        else
          if (columns (DistParameter) != columns (X))
            error (strcat ("pdist: DistParameter for mahalanobis", ...
                           " distance must be a covariance matrix with", ...
                           " the same number of columns as X."));
          endif
          [~, p] = chol (DistParameter);
          if (p != 0)
            error (strcat ("pdist: covariance matrix for mahalanobis", ...
                           " distance must be symmetric and positive", ...
                           " definite."));
          endif
        endif
        [DP_inv, rc] = inv (DistParameter);
        if (rc < eps)
          warning (sprintf (strcat ("pdist: matrix is close to singular", ...
                   " or badly scaled.\n RCOND = %e. Results may be inaccurate."), rc));
        endif
      case 'minkowski'
        if (isempty (DistParameter))
          DistParameter = 2;
        else
          if (! (isnumeric (DistParameter) && isscalar (DistParameter)
                                           && DistParameter > 0))
            error (strcat ("pdist: DistParameter for minkowski distance", ...
                           " must be a positive scalar."));
          endif
        endif
        p_exp = DistParameter;
        p_inv = 1 / DistParameter;
      case 'cosine'
        sx = sum (X .^ 2, 2) .^ (-1 / 2);

      case 'correlation'
        Xc = X - mean (X, 2);
        nc = sqrt (sum (Xc .^ 2, 2));

      case 'spearman'
        rX = zeros (size (X), class (X));
        for i = 1:N
          rX(i,:) = tiedrank (X(i,:));
        endfor
        Xc = rX - (columns (X) + 1) / 2;
        nc = sqrt (sum (Xc .^ 2, 2));
    endswitch

    idx = 0;
    for i = 1:(N-1)
      j = (i+1):N;
      switch (Distance)
        case 'euclidean'
          d = sqrt (sum ((X(i,:) - X(j,:)) .^ 2, 2));
        case 'squaredeuclidean'
          d = sum ((X(i,:) - X(j,:)) .^ 2, 2);
        case 'seuclidean'
          d = sqrt (sum (((X(i,:) - X(j,:)) ./ DistParameter) .^ 2, 2));
        case 'mahalanobis'
          Z = X(i,:) - X(j,:);
          d = sqrt (sum ((Z * DP_inv) .* Z, 2));
        case 'cityblock'
          d = sum (abs (X(i,:) - X(j,:)), 2);
        case 'minkowski'
          d = sum (abs (X(i,:) - X(j,:)) .^ p_exp, 2) .^ p_inv;
        case 'chebychev'
          a = abs (X(i,:) - X(j,:));
          d = max (a, [], 2);
          d(any (isnan (a), 2)) = NaN;
        case 'cosine'
          d = 1 - sum (X(i,:) .* X(j,:), 2) * sx(i) .* sx(j);
        case {'correlation', 'spearman'}
          d = 1 - sum (Xc(i,:) .* Xc(j,:), 2) ./ (nc(i) * nc(j));
        case 'hamming'
          d = mean (X(i,:) != X(j,:), 2);
        case 'jaccard'
          nz = (X(i,:) != 0 | X(j,:) != 0);
          d = sum ((X(i,:) != X(j,:)) & nz, 2) ./ sum (nz, 2);
      endswitch
      D(idx + (1:(N-i))) = d;
      idx += N - i;
    endfor

    ## A similarity a rounding step above one would give a negative distance,
    ## which MATLAB never returns.  A NaN compares false and is left alone.
    if (any (strcmp (Distance, {'cosine', 'correlation', 'spearman'})))
      D(D < 0) = 0;
    endif
  endif

endfunction

## Test output
%!shared xy, t, eucl, x
%! xy = [0 1; 0 2; 7 6; 5 6];
%! t = 1e-3;
%! eucl = @(v,m) sqrt (sumsq (repmat (v,rows (m),1)-m,2));
%! x = [1 2 3; 4 5 6; 7 8 9; 3 2 1];
%!assert_equal (pdist (xy),                 [1.000 8.602 7.071 8.062 6.403 2.000], t);
%!assert_equal (pdist (xy, eucl),           [1.000 8.602 7.071 8.062 6.403 2.000], t);
%!assert_equal (pdist (xy, 'euclidean'),    [1.000 8.602 7.071 8.062 6.403 2.000], t);
%!assert_equal (pdist (xy, 'seuclidean'),   [0.380 2.735 2.363 2.486 2.070 0.561], t);
%!assert_equal (pdist (xy, 'mahalanobis'),  [1.384 1.967 2.446 2.384 1.535 2.045], t);
%!assert_equal (pdist (xy, 'cityblock'),    [1.000 12.00 10.00 11.00 9.000 2.000], t);
%!assert_equal (pdist (xy, 'minkowski'),    [1.000 8.602 7.071 8.062 6.403 2.000], t);
%!assert_equal (pdist (xy, 'minkowski', 3), [1.000 7.763 6.299 7.410 5.738 2.000], t);
%!assert_equal (pdist (xy, 'cosine'),       [0.000 0.349 0.231 0.349 0.231 0.013], t);
%!assert_equal (pdist (xy, 'correlation'),  [0.000 2.000 0.000 2.000 0.000 2.000], t);
%!assert_equal (pdist (xy, 'spearman'),     [0.000 2.000 0.000 2.000 0.000 2.000], t);
%!assert_equal (pdist (xy, 'hamming'),      [0.500 1.000 1.000 1.000 1.000 0.500], t);
%!assert_equal (pdist (xy, 'jaccard'),      [1.000 1.000 1.000 1.000 1.000 0.500], t);
%!assert_equal (pdist (xy, 'chebychev'),    [1.000 7.000 5.000 7.000 5.000 2.000], t);
%!assert_equal (pdist (x), [5.1962, 10.3923, 2.8284, 5.1962, 5.9161, 10.7703], 1e-4);
%!assert_equal (pdist (x, 'euclidean'), ...
%!        [5.1962, 10.3923, 2.8284, 5.1962, 5.9161, 10.7703], 1e-4);
%!assert_equal (pdist (x, eucl), ...
%!        [5.1962, 10.3923, 2.8284, 5.1962, 5.9161, 10.7703], 1e-4);
%!assert_equal (pdist (x, 'squaredeuclidean'), [27, 108, 8, 27, 35, 116]);
%!assert_equal (pdist (x, 'seuclidean'), ...
%!        [1.8071, 3.6142, 0.9831, 1.8071, 1.8143, 3.4854], 1e-4);
%!warning<pdist: matrix is close to singular> ...
%! pdist (x, 'mahalanobis');
%!assert_equal (pdist (x, 'cityblock'), [9, 18, 4, 9, 9, 18]);
%!assert_equal (pdist (x, 'minkowski'), ...
%!        [5.1962, 10.3923, 2.8284, 5.1962, 5.9161, 10.7703], 1e-4);
%!assert_equal (pdist (x, 'minkowski', 3), ...
%!        [4.3267, 8.6535, 2.5198, 4.3267, 5.3485, 9.2521], 1e-4);
%!assert_equal (pdist (x, 'cosine'), ...
%!        [0.0254, 0.0406, 0.2857, 0.0018, 0.1472, 0.1173], 1e-4);
%!assert_equal (pdist (x, 'correlation'), [0, 0, 2, 0, 2, 2], 1e-14);
%!assert_equal (pdist (x, 'spearman'), [0, 0, 2, 0, 2, 2], 1e-14);
%!assert_equal (pdist (x, 'hamming'), [1, 1, 2/3, 1, 1, 1]);
%!assert_equal (pdist (x, 'jaccard'), [1, 1, 2/3, 1, 1, 1]);
%!assert_equal (pdist (x, 'chebychev'), [3, 6, 2, 3, 5, 8]);

%!test
%! X = [0, 0; 3, 4; 3, 0; NaN, 2];
%! assert_equal (pdist (X, 'fasteuclidean'), [5, 3, NaN, 4, NaN, NaN]);
%! assert_equal (pdist (X, 'fastsquaredeuclidean'), ...
%!               [25, 9, NaN, 16, NaN, NaN]);
%!test
%! ## The result is single when the distance function returns single
%! metric = @(a, b) sum (abs (a - b), 2);
%! X = [1, 2; 3, 4; 7, 6];
%! assert_equal (pdist (single (X), metric), single ([4, 10, 6]));
%! assert_equal (pdist (X, @(a, b) single (metric (a, b))), ...
%!               single ([4, 10, 6]));
%!test
%! metric = @(a, b) double (sum (abs (a - b), 2));
%! assert_equal (pdist (single ([1; 3; 7]), metric), [2, 6, 4]);

## Integers are converted to double, for them not to saturate
%!shared X
%! X = [10, 10; 200, 40; 12, 250];
%!assert_equal (pdist (uint8 (X)), pdist (X));
%!assert_equal (pdist (uint8 (X), 'squaredeuclidean'), [37000, 57604, 79444]);
%!assert_equal (pdist (uint8 (X), 'fasteuclidean'), pdist (X, 'fasteuclidean'));
%!assert_equal (pdist (uint8 (X), 'seuclidean'), pdist (X, 'seuclidean'));
%!assert_equal (pdist (uint8 (X), 'mahalanobis'), pdist (X, 'mahalanobis'));
%!assert_equal (pdist (uint8 (X), 'cityblock'), [220, 242, 398]);
%!assert_equal (pdist (uint8 (X), 'chebychev'), [190, 240, 210]);
%!assert_equal (pdist (uint8 (X), 'minkowski', 3), pdist (X, 'minkowski', 3));
%!assert_equal (pdist (int16 (X), 'cosine'), pdist (X, 'cosine'));
%!assert_equal (pdist (X, 'seuclidean', uint8 ([3, 7])), ...
%!              pdist (X, 'seuclidean', [3, 7]));
%!assert_equal (pdist (uint8 ([1, 2])), zeros (1, 0));
%!test
%! Y = repmat (uint8 (X), 334, 1);
%! assert_equal (pdist (Y), pdist (double (Y)));

## The result is single for single X, whatever the metric and the size
%!shared X, Y
%! X = single ([1, 2, 4; 2, 1, 5; 7, 3, 3]);
%! Y = repmat (X, 334, 1);
%!assert_equal (class (pdist (X, 'hamming')), 'single');
%!assert_equal (class (pdist (X, 'jaccard')), 'single');
%!assert_equal (class (pdist (X, 'spearman')), 'single');
%!assert_equal (class (pdist (Y)), 'single');
%!assert_equal (class (pdist (Y, 'hamming')), 'single');
%!assert_equal (class (pdist (Y, 'spearman')), 'single');
%!assert_equal (pdist (double (X), 'minkowski', single (3)), ...
%!              pdist (double (X), 'minkowski', 3));

%!test
%! ## A Minkowski exponent of Inf is the Chebyshev distance, as in MATLAB
%! ## R2026b, on the vectorised path and on the blocked one for large N.
%! X = [1, 2; 4, 6; 0, 0];
%! assert_equal (pdist (X, 'minkowski', Inf), [4, 2, 6]);
%! Y = repmat (X, 334, 1);
%! assert_equal (pdist (Y, 'minkowski', Inf), pdist (Y, 'chebychev'));
%!assert_equal (pdist ([1, NaN; 4, 6; 0, 0], 'chebychev'), [NaN, NaN, 6]);
%!assert_equal (pdist ([1, NaN; 4, 6; 0, 0], 'minkowski', Inf), [NaN, NaN, 6]);
%!test
%! ## Inf - Inf is NaN, and so is the distance, as for every other metric;
%! ## MATLAB R2024a passes over it and gives 1 for the second pair.
%! assert_equal (pdist ([1, Inf; 4, 6; 0, Inf], 'chebychev'), [Inf, NaN, Inf]);
%!test
%! D = pdist ([1, Inf; 4, 6; 0, Inf], 'minkowski', Inf);
%! assert_equal (D, [Inf, NaN, Inf]);
%!test
%! D = pdist ([1, NaN; zeros(1001,2)], 'chebychev');
%! assert_equal (find (isnan (D)), 1:1001);
%!test
%! D = pdist ([1, Inf; 0, Inf; zeros(1000,2)], 'chebychev');
%! assert_equal (find (isnan (D)), 1);

%!test
%! ## A row is never at a negative distance from itself, the similarity of
%! ## identical rows being able to round a step above one.
%! X = [-3, -3; -3, -3];
%! assert_equal (pdist (X, "cosine") >= 0, true);

%!test
%! ## Neither do the other two metrics built as one minus a similarity, on
%! ## either the vectorised path or the blocked one taken for large N.
%! Y = [1, 2, 4; 2, 4, 8; -1, -2, -4; 3, 6, 12];
%! for m = {"cosine", "correlation", "spearman"}
%!   assert_equal (any (pdist (Y, m{1}) < 0), false);
%!   assert_equal (any (pdist (repmat (Y, 300, 1), m{1}) < 0), false);
%! endfor
