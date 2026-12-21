## Copyright (C) 2014-2019 Piotr Dollar <pdollar@gmail.com>
## Copyright (C) 2024-2025 Andreas Bertsatos <abertsatos@biol.uoa.gr>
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
## @deftypefn  {statistics} {@var{D} =} pdist2 (@var{X}, @var{Y})
## @deftypefnx {statistics} {@var{D} =} pdist2 (@var{X}, @var{Y}, @var{Distance})
## @deftypefnx {statistics} {@var{D} =} pdist2 (@var{X}, @var{Y}, @var{Distance}, @var{DistParameter})
## @deftypefnx {statistics} {@var{D} =} pdist2 (@dots{}, @var{Name}, @var{Value})
## @deftypefnx {statistics} {[@var{D}, @var{I}] =} pdist2 (@dots{}, @var{Name}, @var{Value})
##
## Compute pairwise distance between two sets of vectors.
##
## @code{@var{D} = pdist2 (@var{X}, @var{Y})} calculates the euclidean distance
## between each pair of observations in @var{X} and @var{Y}.  Let @var{X} be an
## @math{M*P} matrix representing @math{M} points in @math{P}-dimensional space
## and @var{Y} be an @math{N*P} matrix representing another set of points in the
## same space.  This function computes the @math{M*N} distance matrix @var{D},
## where @qcode{@var{D}(i,j)} is the distance between @qcode{@var{X}(i,:)} and
## @qcode{@var{Y}(j,:)}.
##
## @code{@var{D} = pdist2 (@var{X}, @var{Y}, @var{Distance})} returns the
## distance between each pair of observations in @var{X} and @var{Y} using the
## metric specified by @var{Distance}, which can be any of the following
## options.
##
## @multitable @columnfractions 0.23 0.65
## @item @qcode{'euclidean'} @tab Euclidean distance.
## @item @qcode{'fasteuclidean'} @tab Euclidean distance computed with an
## alternative algorithm which may be faster but might reduce accuracy.
## @item @qcode{'squaredeuclidean'} @tab Squared Euclidean distance.
## @item @qcode{'fastsquaredeuclidean'} @tab Euclidean distance computed
## with an alternative algorithm which may be faster but might reduce accuracy.
## @item @qcode{'seuclidean'} @tab standardized Euclidean distance.  Each
## coordinate difference between the rows in @var{X} and the query matrix
## @var{Y} is scaled by dividing by the corresponding element of the standard
## deviation computed from @var{X}.  A different scaling vector can be specified
## with the subsequent @var{DistParameter} input argument.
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
## function of the form @code{function @var{D2} = distfun (@var{ZI}, @var{ZJ})},
## where @var{ZI} is a @math{1*P} vector containing a single observation in
## @math{P}-dimensional space, @var{ZJ} is an @math{N*P} matrix containing an
## arbitrary number of observations in the same @math{P}-dimensional space, and
## @var{D2} is an @math{N*1} vector of distances, where @qcode{@var{D2}(k)} is
## the distance between observations @var{ZI} and @qcode{@var{ZJ}(k,:)}.  It is
## called for each row of @var{Y} as @var{ZI}, with all of @var{X} as @var{ZJ}.
## @end multitable
##
## @code{@var{D} = pdist2 (@var{X}, @var{Y}, @var{Distance},
## @var{DistParameter})}
## returns the distance using the metric specified by @var{Distance} and
## @var{DistParameter}.  The latter one can only be specified when the selected
## @var{Distance} is @qcode{'seuclidean'}, @qcode{'minkowski'}, and
## @qcode{'mahalanobis'}.
##
## @code{@var{D} = pdist2 (@dots{}, @var{Name}, @var{Value})}  for any previous
## arguments, modifies the computation using @var{Name}-@var{Value} parameters.
## @itemize
## @item
## @code{@var{D} = pdist2 (@var{X}, @var{Y}, @var{Distance}, @qcode{'Smallest'},
## @var{K})} computes the distance using the metric specified by
## @var{Distance} and returns the @var{K} smallest pairwise distances to
## observations in @var{X} for each observation in @var{Y} in ascending order.
## @item
## @code{@var{D} = pdist2 (@var{X}, @var{Y}, @var{Distance},
## @var{DistParameter},
## @qcode{'Largest'}, @var{K})} computes the distance using the metric specified
## by @var{Distance} and @var{DistParameter} and returns the @var{K} largest
## pairwise distances in descending order.
## @end itemize
##
## In either order, @qcode{NaN} distances come last.
##
## @code{[@var{D}, @var{I}] = pdist2 (@dots{}, @var{Name}, @var{Value})} also
## returns the matrix @var{I}, which contains the indices of the observations in
## @var{X} corresponding to the distances in @var{D}.  You must specify either
## @qcode{'Smallest'} or @qcode{'Largest'} as an optional @var{Name}-@var{Value}
## pair argument to compute the second output argument.
##
## For the named metrics, @var{D} is single when @var{X} or @var{Y} is single
## and double otherwise.  Integers are converted to double.  For a custom
## distance function, @var{X} and @var{Y} are passed on as they are.
##
## @seealso{pdist, knnsearch, rangesearch}
## @end deftypefn

function [D, I] = pdist2 (X, Y, varargin)

  ## Check input data
  if (nargin < 2)
    error ("pdist2: too few input arguments.");
  endif
  if (size (X, 2) != size (Y, 2))
    error ("pdist2: X and Y must have equal number of columns.");
  endif
  if (ndims (X) != 2 || ndims (Y) != 2)
    error ("pdist2: X and Y must be 2 dimensional matrices.");
  endif

  ## Add default values
  Distance = 'euclidean';   # Distance metric
  DistParameter = [];       # Distance parameter
  SortOrder = [];           # Flag for sorting distances to find

  ## Parse additional Distance metric and Distance parameter (if available)
  DMs = {'euclidean', 'squaredeuclidean', 'seuclidean', ...
         'fasteuclidean', 'fastsquaredeuclidean', ...
         'chebychev', 'cityblock', 'cosine', 'correlation', ...
         'mahalanobis', 'minkowski', 'hamming', 'jaccard', 'spearman'};
  if (numel (varargin) > 0)
    if (any (strcmpi (DMs, varargin{1})))
      Distance = tolower (varargin{1});
      varargin(1) = [];
      if (numel (varargin) > 0)
        if (isnumeric (varargin{1}))
          DistParameter = varargin{1};
          varargin(1) = [];
        endif
      endif
    elseif (is_function_handle (varargin{1}))
      Distance = varargin{1};
      varargin(1) = [];
      if (numel (varargin) > 0)
        if (isnumeric (varargin{1}))
          DistParameter = varargin{1};
          varargin(1) = [];
        endif
      endif
    endif
  endif

  ## Parse additional parameters in Name/Value pairs
  parcount = 0;
  while (numel (varargin) > 0)
    if (numel (varargin) < 2)
      error ("pdist2: missing value in optional name/value paired arguments.");
    endif
    switch (tolower (varargin{1}))
      case 'smallest'
        SortOrder = 'ascend';
        K = varargin{2};
        parcount += 1;
      case 'largest'
        SortOrder = 'descend';
        K = varargin{2};
        parcount += 1;
      otherwise
        error ("pdist2: invalid NAME in optional pairs of arguments.");
    endswitch
    varargin(1:2) = [];
  endwhile

  ## Check additional arguments
  if (parcount > 0)
    if (fix (K) != K || K < 1)
      error ("pdist2: K must be a positive integer value.");
    endif
  endif
  if (parcount > 1)
    error ("pdist2: you can only specify either 'Smallest' or 'Largest'.");
  endif
  if (isempty (SortOrder) && nargout > 1)
    error (strcat ("pdist2: 'Smallest' or 'Largest' must be", ...
                   " specified to compute second output."));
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
    D_class = 'double';
    if (isa (X, 'single') || isa (Y, 'single'))
      D_class = 'single';
    endif
    X = cast (X, D_class);
    Y = cast (Y, D_class);
    DistParameter = cast (DistParameter, D_class);
  endif

  ## FAST PATH: Optimization for fast Euclidean algorithm
  fast_algs = {'fasteuclidean', 'fastsquaredeuclidean'};
  if (ischar (Distance) && ismember (Distance, fast_algs))

    ## sumsq avoids the temporary memory of X.^2
    ## D = ||x||^2 + ||y||^2 - 2x.y
    D = sumsq (X, 2) + sumsq (Y, 2).' - 2 * (X * Y');

    ## Clip negative roundoff without turning undefined distances into zeros.
    D(D < 0) = 0;

    if (strcmp (Distance, 'fasteuclidean'))
      D = sqrt (D);
    endif

    ## Handle SortOrder (Smallest/Largest) output if requested
    if (nargout > 1 || parcount)
      [D, I] = sort_distances (D, SortOrder, K);
    endif

    return;
  endif

  ## Threshold for switching between vectorized and blocked computation
  M = size (X, 1);
  Nrows = size (Y, 1);
  N_threshold = 500;

  ## A custom function and the ranks of 'spearman' need at least one pair
  needs_pair = is_function_handle (Distance) || strcmp (Distance, 'spearman');
  if (needs_pair && (M == 0 || Nrows == 0))
    if (parcount)
      M = min (M, K);
    endif
    D = I = zeros (M, Nrows);
    if (isa (X, 'single') || isa (Y, 'single'))
      D = single (D);
    endif
    return;
  endif

  ## Handle a function handle (one row of Y at a time against all of X)
  if (is_function_handle (Distance))
    ## Check the input output sizes of the user function
    D2 = [];
    try
      D2 = Distance(Y(1,:), X);
    catch ME
      error ("pdist2: invalid function handle for distance metric.");
    end_try_catch
    if (! isequal (size (D2), [M, 1]))
      error ("pdist2: custom distance function produces wrong output size.");
    endif
    ## Evaluate user defined distance metric function
    D = zeros (M, Nrows);
    if (isa (D2, 'single'))
      D = single (D);
    endif
    for r = 1:Nrows
      D(:,r) = feval (Distance, Y(r,:), X);
    endfor

    if (nargout > 1 || parcount)
      [D, I] = sort_distances (D, SortOrder, K);
    endif
    return;
  endif

  ## For small M and N: use original vectorized implementation (fast, O(M*N*P) memory)
  ## For large M or N: use blocked row-by-row computation (slower, O(N*P) memory)
  if (max (M, Nrows) < N_threshold)
    ## Original vectorized implementation
    if (strcmp (Distance, 'cosine'))
      X_inv_norm = 1 ./ sqrt (sumsq (X, 2));
      Y_inv_norm = 1 ./ sqrt (sumsq (Y, 2));

      ## Normalize the matrices in-place (broadcasting)
      X = X .* X_inv_norm;
      Y = Y .* Y_inv_norm;

      ## Cosine distance = 1 - dot_product (normalized vectors)
      D = 1 - (X * Y');
      ## A similarity a rounding step above one would give a negative
      ## distance, which MATLAB never returns.  Only the sign is corrected:
      ## parallel rows still land a rounding step above zero in both
      ## engines.  A NaN compares false and is left alone.
      D(D < 0) = 0;

    else
      ## Create indexing grid
      [ix, iy] = meshgrid (1:M, 1:Nrows);

      switch (Distance)
        case 'euclidean'
          D = sqrt (sum ((X(ix(:),:) - Y(iy(:),:)) .^ 2, 2));

        case 'squaredeuclidean'
          D = sum ((X(ix(:),:) - Y(iy(:),:)) .^ 2, 2);

        case 'seuclidean'
          if (isempty (DistParameter))
            DistParameter = std (X, [], 1);
          else
            if (numel (DistParameter) != columns (X))
              error (strcat ("pdist2: DistParameter for standardized", ...
                             " euclidean must be a vector of equal length", ...
                             " to the number of columns in X."));
            endif
            if (any (DistParameter < 0))
              error (strcat ("pdist2: DistParameter for standardized", ...
                             " euclidean must be a nonnegative vector."));
            endif
          endif
          DistParameter(DistParameter == 0) = 1;  # fix constant variable
          D = sqrt (sum (((X(ix(:),:) - Y(iy(:),:)) ./ DistParameter) .^ 2, 2));

        case 'mahalanobis'
          if (isempty (DistParameter))
            DistParameter = cov (X(! any (isnan (X), 2),:));
          else
            if (columns (DistParameter) != columns (X))
              error (strcat ("pdist2: DistParameter for mahalanobis", ...
                             " distance must be a covariance matrix with", ...
                             " the same number of columns as X."));
            endif
            [~, p] = chol (DistParameter);
            if (p != 0)
              error (strcat ("pdist2: covariance matrix for mahalanobis", ...
                             " distance must be symmetric and positive", ...
                             " definite."));
            endif
          endif
          ## Catch warning if matrix is close to singular or badly scaled.
          [DP_inv, rc] = inv (DistParameter);
          if (rc < eps)
            msg = sprintf (strcat ("pdist2: matrix is close to", ...
                                   " singular or badly scaled.\n RCOND = ", ...
                                   " %e. Results may be inaccurate."), rc);
            warning (msg);
          endif
          dxy = X(ix(:),:) - Y(iy(:),:);
          D = sqrt (sum ((dxy * DP_inv) .* dxy, 2));

        case 'cityblock'
          D = sum (abs (X(ix(:),:) - Y(iy(:),:)), 2);

        case 'minkowski'
          if (isempty (DistParameter))
            DistParameter = 2;
          else
            if (! (isnumeric (DistParameter) && isscalar (DistParameter)
                                             && DistParameter > 0))
              error (strcat ("pdist2: DistParameter for minkowski distance", ...
                             " must be a positive scalar."));
            endif
          endif
          D = sum (abs (X(ix(:),:) - Y(iy(:),:)) .^ DistParameter, 2) .^ ...
                  (1 / DistParameter);

        case 'chebychev'
          A = abs (X(ix(:),:) - Y(iy(:),:));
          D = max (A, [], 2);
          ## max passes over NaN, so a pair is marked by hand wherever a
          ## coordinate difference is NaN, from a NaN in either row or from
          ## Inf - Inf, as every other metric leaves it.  MATLAB passes over
          ## the second.
          D(any (isnan (A), 2)) = NaN;

        case 'correlation'
          mX = mean (X(ix(:),:), 2);
          mY = mean (Y(iy(:),:), 2);
          xy = sum ((X(ix(:),:) - mX) .* (Y(iy(:),:) - mY), 2);
          xx = sqrt (sum ((X(ix(:),:) - mX) .* (X(ix(:),:) - mX), 2));
          yy = sqrt (sum ((Y(iy(:),:) - mY) .* (Y(iy(:),:) - mY), 2));
          D = 1 - (xy ./ (xx .* yy));
          D(D < 0) = 0;

        case 'hamming'
          D = mean (abs (X(ix(:),:) != Y(iy(:),:)), 2);

        case 'jaccard'
          xy0 = (X(ix(:),:) != 0 | Y(iy(:),:) != 0);
          D = sum ((X(ix(:),:) != Y(iy(:),:)) & xy0, 2) ./ sum (xy0, 2);

        case 'spearman'
          for i = 1:M
            rX(i,:) = tiedrank (X(i,:));
          endfor
          for i = 1:Nrows
            rY(i,:) = tiedrank (Y(i,:));
          endfor
          rM = (size (X, 2) + 1) / 2;
          xy = sum ((rX(ix(:),:) - rM) .* (rY(iy(:),:) - rM), 2);
          xx = sqrt (sum ((rX(ix(:),:) - rM) .* (rX(ix(:),:) - rM), 2));
          yy = sqrt (sum ((rY(iy(:),:) - rM) .* (rY(iy(:),:) - rM), 2));
          D = 1 - (xy ./ (xx .* yy));
          D(D < 0) = 0;
      endswitch

      ## From vector to matrix
      D = cast (reshape (D, Nrows, M)', D_class);

    endif

  else
    ## Blocked row-by-row computation for large M or N (avoids O(M*N*P) memory)
    D = zeros (M, Nrows, D_class);

    ## Precompute metric-specific data
    switch (Distance)
      case 'seuclidean'
        if (isempty (DistParameter))
          DistParameter = std (X, [], 1);
        else
          if (numel (DistParameter) != columns (X))
            error (strcat ("pdist2: DistParameter for standardized", ...
                           " euclidean must be a vector of equal length", ...
                           " to the number of columns in X."));
          endif
          if (any (DistParameter < 0))
            error (strcat ("pdist2: DistParameter for standardized", ...
                           " euclidean must be a nonnegative vector."));
          endif
        endif
        DistParameter(DistParameter == 0) = 1;

      case 'mahalanobis'
        if (isempty (DistParameter))
          DistParameter = cov (X(! any (isnan (X), 2),:));
        else
          if (columns (DistParameter) != columns (X))
            error (strcat ("pdist2: DistParameter for mahalanobis", ...
                           " distance must be a covariance matrix with", ...
                           " the same number of columns as X."));
          endif
          [~, p] = chol (DistParameter);
          if (p != 0)
            error (strcat ("pdist2: covariance matrix for mahalanobis", ...
                           " distance must be symmetric and positive", ...
                           " definite."));
          endif
        endif
        [DP_inv, rc] = inv (DistParameter);
        if (rc < eps)
          msg = sprintf (strcat ("pdist2: matrix is close to", ...
                                 " singular or badly scaled.\n RCOND = ", ...
                                 " %e. Results may be inaccurate."), rc);
          warning (msg);
        endif

      case 'minkowski'
        if (isempty (DistParameter))
          DistParameter = 2;
        else
          if (! (isnumeric (DistParameter) && isscalar (DistParameter)
                                           && DistParameter > 0))
            error (strcat ("pdist2: DistParameter for minkowski distance", ...
                           " must be a positive scalar."));
          endif
        endif

      case 'cosine'
        sx = sum (X .^ 2, 2) .^ (-1 / 2);
        sy = sum (Y .^ 2, 2) .^ (-1 / 2);

      case 'spearman'
        rX = zeros (size (X));
        rY = zeros (size (Y));
        for i = 1:M
          rX(i,:) = tiedrank (X(i,:));
        endfor
        for i = 1:Nrows
          rY(i,:) = tiedrank (Y(i,:));
        endfor
        rM = (size (X, 2) + 1) / 2;
    endswitch

    ## Row-by-row computation with switch outside loop
    switch (Distance)
      case 'euclidean'
        for i = 1:M
          D(i,:) = sqrt (sum ((X(i,:) - Y) .^ 2, 2))';
        endfor

      case 'squaredeuclidean'
        for i = 1:M
          D(i,:) = sum ((X(i,:) - Y) .^ 2, 2)';
        endfor

      case 'seuclidean'
        for i = 1:M
          D(i,:) = sqrt (sum (((X(i,:) - Y) ./ DistParameter) .^ 2, 2))';
        endfor

      case 'mahalanobis'
        for i = 1:M
          dxy = X(i,:) - Y;
          D(i,:) = sqrt (sum ((dxy * DP_inv) .* dxy, 2))';
        endfor

      case 'cityblock'
        for i = 1:M
          D(i,:) = sum (abs (X(i,:) - Y), 2)';
        endfor

      case 'minkowski'
        for i = 1:M
          D(i,:) = (sum (abs (X(i,:) - Y) .^ DistParameter, 2) .^ (1 / DistParameter))';
        endfor

      case 'chebychev'
        ## A NaN coordinate difference makes the distance NaN, as above
        for i = 1:M
          A = abs (X(i,:) - Y);
          d = max (A, [], 2);
          d(any (isnan (A), 2)) = NaN;
          D(i,:) = d';
        endfor

      case 'cosine'
        for i = 1:M
          d = (1 - sum (X(i,:) .* Y, 2) .* sx(i) .* sy)';
          d(d < 0) = 0;
          D(i,:) = d;
        endfor

      case 'correlation'
        for i = 1:M
          mXi = mean (X(i,:));
          mY = mean (Y, 2);
          xy = sum ((X(i,:) - mXi) .* (Y - mY), 2);
          xx = sqrt (sum ((X(i,:) - mXi) .^ 2));
          yy = sqrt (sum ((Y - mY) .^ 2, 2));
          d = (1 - (xy ./ (xx .* yy)))';
          d(d < 0) = 0;
          D(i,:) = d;
        endfor

      case 'hamming'
        for i = 1:M
          D(i,:) = mean (abs (X(i,:) != Y), 2)';
        endfor

      case 'jaccard'
        for i = 1:M
          xy0 = (X(i,:) != 0 | Y != 0);
          D(i,:) = (sum ((X(i,:) != Y) & xy0, 2) ./ sum (xy0, 2))';
        endfor

      case 'spearman'
        for i = 1:M
          xy = sum ((rX(i,:) - rM) .* (rY - rM), 2);
          xx = sqrt (sum ((rX(i,:) - rM) .^ 2));
          yy = sqrt (sum ((rY - rM) .^ 2, 2));
          d = (1 - (xy ./ (xx .* yy)))';
          d(d < 0) = 0;
          D(i,:) = d;
        endfor
    endswitch
  endif

  if (nargout > 1 || parcount)
    [D, I] = sort_distances (D, SortOrder, K);
  endif

endfunction

## Keep the first K distances of each column in the given order, NaN last
function [D, I] = sort_distances (D, SortOrder, K)
  [D, I] = sort (D, 1, SortOrder);
  M = size (D, 1);
  n_nan = sum (isnan (D), 1);
  if (strcmp (SortOrder, 'descend') && any (n_nan))
    ## A descending sort puts NaN first, so rotate each column past its NaNs
    idx = mod ((0:M-1)' + n_nan, M) + 1 + M * (0:columns (D)-1);
    D = D(idx);
    I = I(idx);
  endif
  K = min (M, K);
  D = D(1:K,:);
  I = I(1:K,:);
endfunction


## Test output
%!shared x, y, xx
%! x = [1, 1, 1; 2, 2, 2; 3, 3, 3];
%! y = [0, 0, 0; 1, 2, 3; 0, 2, 4; 4, 7, 1];
%! xx = [1 2 3; 4 5 6; 7 8 9; 3 2 1];
%!test
%! d = sqrt ([3, 5, 11, 45; 12, 2, 8, 30; 27, 5, 11, 21]);
%! assert_equal (pdist2 (x, y), d);
%!test
%! X = [1, NaN; 2, 3; 6, 3];
%! Y = [3, 3; 4, NaN];
%! d = [NaN, NaN; 1, NaN; 3, NaN];
%! assert_equal (pdist2 (X, Y, 'fasteuclidean'), d);
%! assert_equal (pdist2 (X, Y, 'fastsquaredeuclidean'), d .^ 2);
%! for metric = {'fasteuclidean', 'fastsquaredeuclidean'}
%!   [D, I] = pdist2 (X, Y(1,:), metric{1}, 'Smallest', 1);
%!   assert_equal ({D, I}, {1, 2});
%! endfor
%!test
%! ## NaN distances come last with 'Largest', each column on its own
%! X = [1, NaN; 2, 3; 6, 3; NaN, 1; 3, 3];
%! Y = [3, 3; 6, 3; NaN, 2];
%! [D, I] = pdist2 (X, Y, 'euclidean', 'Largest', 5);
%! assert_equal (D, [3, 4, NaN; 1, 3, NaN; 0, 0, NaN; NaN(2, 3)]);
%! assert_equal (I, [3, 2, 1; 2, 5, 2; 5, 3, 3; 1, 1, 4; 4, 4, 5]);
%!test
%! [D, I] = pdist2 ([1; NaN; 3], 0, 'fasteuclidean', 'Largest', 2);
%! assert_equal ({D, I}, {[3; 1], [3; 1]});
%!test
%! [D, I] = pdist2 ([1; NaN; 3], 0, @(a, b) abs (a - b), 'Largest', 2);
%! assert_equal ({D, I}, {[3; 1], [3; 1]});
%!test
%! d = [5.1962, 2.2361, 3.3166, 6.7082; ...
%!      3.4641, 2.2361, 3.3166, 5.4772];
%! i = [3, 1, 1, 1; 2, 3, 3, 2];
%! [D, I] = pdist2 (x, y, 'euclidean', 'largest', 2);
%! assert_equal ({D, I}, {d, i}, 1e-4);
%!test
%! d = [1.7321, 1.4142, 2.8284, 4.5826; ...
%!      3.4641, 2.2361, 3.3166, 5.4772];
%! i = [1, 2, 2, 3;2, 1, 1, 2];
%! [D, I] = pdist2 (x, y, 'euclidean', 'smallest', 2);
%! assert_equal ({D, I}, {d, i}, 1e-4);
%!test
%! yy = [1 2 3;5 6 7;9 5 1];
%! d = [0, 6.1644, 5.3852; 1.4142, 6.9282, 8.7750; ...
%!      3.7417, 7.0711, 9.9499; 6.1644, 10.4881, 10.3441];
%! i = [2, 4, 4; 3, 2, 2; 1, 3, 3; 4, 1, 1];
%! [D, I] = pdist2 (y, yy, 'euclidean', 'smallest', 4);
%! assert_equal ({D, I}, {d, i}, 1e-4);
%!test
%! yy = [1 2 3;5 6 7;9 5 1];
%! d = [0, 38, 29; 2, 48, 77; 14, 50, 99; 38, 110, 107];
%! i = [2, 4, 4; 3, 2, 2; 1, 3, 3; 4, 1, 1];
%! [D, I] = pdist2 (y, yy, 'squaredeuclidean', 'smallest', 4);
%! assert_equal ({D, I}, {d, i}, 1e-4);
%!test
%! yy = [1 2 3;5 6 7;9 5 1];
%! d = [0, 3.3256, 2.7249; 0.7610, 3.3453, 4.4799; ...
%!      1.8514, 3.3869, 5.0703; 2.5525, 5.0709, 5.1297];
%! i = [2, 2, 4; 3, 4, 2; 1, 3, 1; 4, 1, 3];
%! [D, I] = pdist2 (y, yy, 'seuclidean', 'smallest', 4);
%! assert_equal ({D, I}, {d, i}, 1e-4);
%!test
%! d = [2.1213, 4.2426, 6.3640; 1.2247, 2.4495, 4.4159; ...
%!      3.2404, 4.8990, 6.8191; 2.7386, 4.2426, 6.1237];
%! assert_equal (pdist2 (y, x, 'mahalanobis'), d, 1e-4);
%!test
%! xx = [1, 3, 4; 3, 5, 4; 8, 7, 6];
%! d = [1.3053, 1.8257, 15.0499; 1.3053, 3.3665, 16.5680];
%! i = [2, 2, 2; 3, 4, 4];
%! [D, I] = pdist2 (y, xx, 'mahalanobis', 'smallest', 2);
%! assert_equal ({D, I}, {d, i}, 1e-4);
%!test
%! d = [2.5240, 4.1633, 17.3638; 2.0905, 3.9158, 17.0147];
%! i = [1, 1, 3; 4, 3, 1];
%! [D, I] = pdist2 (y, xx, 'mahalanobis', 'largest', 2);
%! assert_equal ({D, I}, {d, i}, 1e-4);
%!test
%! d = [3, 3, 5, 9; 6, 2, 4, 8; 9, 3, 5, 7];
%! assert_equal (pdist2 (x, y, 'cityblock'), d);
%!test
%! d = [1, 2, 3, 6; 2, 1, 2, 5; 3, 2, 3, 4];
%! assert_equal (pdist2 (x, y, 'chebychev'), d);
%!test
%! d = repmat ([NaN, 0.0742, 0.2254, 0.1472], [3, 1]);
%! assert_equal (pdist2 (x, y, 'cosine'), d, 1e-4);
%!test
%! yy = [1 2 3;5 6 7;9 5 1];
%! d = [0, 0, 0.5; 0, 0, 2; 1.5, 1.5, 2; NaN, NaN, NaN];
%! i = [2, 2, 4; 3, 3, 2; 4, 4, 3; 1, 1, 1];
%! [D, I] = pdist2 (y, yy, 'correlation', 'smallest', 4);
%! assert_equal ({D, I}, {d, i}, eps);
%! [D, I] = pdist2 (y, yy, 'spearman', 'smallest', 4);
%! assert_equal ({D, I}, {d, i}, eps);
%!test
%! d = [1, 2/3, 1, 1; 1, 2/3, 1, 1; 1, 2/3, 2/3, 2/3];
%! i = [1, 1, 1, 2; 2, 2, 3, 3; 3, 3, 2, 1];
%! [D, I] = pdist2 (x, y, 'hamming', 'largest', 4);
%! assert_equal ({D, I}, {d, i}, eps);
%! [D, I] = pdist2 (x, y, 'jaccard', 'largest', 4);
%! assert_equal ({D, I}, {d, i}, eps);
%!test
%! xx = [1, 2, 3, 4; 2, 3, 4, 5; 3, 4, 5, 6];
%! yy = [1, 2, 2, 3; 2, 3, 3, 4];
%! [D, I] = pdist2 (x, y, 'euclidean', 'Smallest', 4);
%! eucldist = @(v,m) sqrt (sumsq (repmat (v,rows (m),1)-m,2));
%! [d, i] = pdist2 (x, y, eucldist, 'Smallest', 4);
%! assert_equal ({D, I}, {d, i});
%!test
%! metric = @(a, b) error ('No pairs to pass to the distance function.');
%! X = [1, 2; 3, 4; 5, 6];
%! Z = zeros (0, 2);
%! assert_equal (pdist2 (Z, X, metric), zeros (0, 3));
%! assert_equal (pdist2 (X, Z, metric), zeros (3, 0));
%! [D, I] = pdist2 (Z, X, metric, 'Smallest', 1);
%! assert_equal ({D, I}, {zeros(0, 3), zeros(0, 3)});
%! [D, I] = pdist2 (X, Z, metric, 'Smallest', 1);
%! assert_equal ({D, I}, {zeros(1, 0), zeros(1, 0)});
%!test
%! ## The function receives one row of Y and all of X, as in MATLAB
%! metric = @(a, b) 100 * a + b;
%! D = pdist2 ([1; 2; 3], [7; 8], metric);
%! assert_equal (D, [701, 801; 702, 802; 703, 803]);
%! [D, I] = pdist2 ([1; 2; 3], [7; 8], metric, 'Largest', 1);
%! assert_equal ({D, I}, {[703, 803], [3, 3]});
%!test
%! ## The result is single when the distance function returns single
%! metric = @(a, b) sum (abs (a - b), 2);
%! X = [1, 2; 3, 4; 5, 6];
%! assert_equal (pdist2 (single (X), X(1:2,:), metric), ...
%!               single ([0, 4; 4, 0; 8, 4]));
%! assert_equal (pdist2 (X, single (X(1:2,:)), metric), ...
%!               single ([0, 4; 4, 0; 8, 4]));
%! [D, I] = pdist2 (single (X), X(1:2,:), metric, 'Largest', 1);
%! assert_equal ({D, I}, {single([8, 4]), [3, 1]});
%!test
%! metric = @(a, b) double (sum (abs (a - b), 2));
%! assert_equal (pdist2 (single ([1; 3]), [1; 2], metric), [0, 1; 2, 1]);
%!test
%! ## Without pairs to measure, the result is single when X or Y is
%! metric = @(a, b) sum (abs (a - b), 2);
%! Z = zeros (0, 2);
%! assert_equal (pdist2 (single (Z), [1, 2], metric), single (zeros (0, 1)));
%! [D, I] = pdist2 ([1, 2], single (Z), metric, 'Smallest', 1);
%! assert_equal ({D, I}, {single(zeros (1, 0)), zeros(1, 0)});
%!test
%! X = [1, 2; 3, 4; 5, 6];
%! Z = zeros (0, 2);
%! assert_equal (pdist2 (Z, X, 'spearman'), zeros (0, 3));
%! assert_equal (pdist2 (X, Z, 'spearman'), zeros (3, 0));
%! assert_equal (pdist2 (Z, Z, 'spearman'), zeros (0, 0));
%! assert_equal (pdist2 (single (X), Z, 'spearman'), single (zeros (3, 0)));
%! [D, I] = pdist2 (X, Z, 'spearman', 'Smallest', 1);
%! assert_equal ({D, I}, {zeros(1, 0), zeros(1, 0)});
%!test
%! ## Integers are converted to double, for them not to saturate
%! X = [10, 10; 200, 40; 12, 250];
%! Y = [100, 100; 7.5, 3];
%! U = uint8 (X);
%! assert_equal (pdist2 (U, U), pdist2 (X, X));
%! assert_equal (pdist2 (U, Y), pdist2 (X, Y));
%! assert_equal (pdist2 (U, Y, 'cosine'), pdist2 (X, Y, 'cosine'));
%! assert_equal (pdist2 (U, Y, 'mahalanobis'), pdist2 (X, Y, 'mahalanobis'));
%! assert_equal (pdist2 (U, Y, 'fasteuclidean'), ...
%!               pdist2 (X, Y, 'fasteuclidean'));
%! assert_equal (pdist2 (U, single (Y)), pdist2 (single (X), single (Y)));
%! assert_equal (pdist2 (X, Y, 'seuclidean', uint8 ([3, 7])), ...
%!               pdist2 (X, Y, 'seuclidean', [3, 7]));
%! V = repmat (X, 200, 1);
%! assert_equal (pdist2 (uint8 (V), Y), pdist2 (V, Y));
%!test
%! ## The result is single when X or Y is, whatever the metric and the size
%! X = [1, 2, 4; 2, 1, 5; 7, 3, 3];
%! Y = repmat (X, 200, 1);
%! assert_equal (class (pdist2 (X, single (X), 'hamming')), 'single');
%! assert_equal (class (pdist2 (single (X), X, 'jaccard')), 'single');
%! assert_equal (class (pdist2 (single (Y), X)), 'single');
%! assert_equal (class (pdist2 (Y, single (X), 'hamming')), 'single');
%!warning<pdist2: matrix is close to singular> ...
%! pdist2 (xx, xx, 'mahalanobis');
%!test
%! ## A Minkowski exponent of Inf is the Chebyshev distance, as in MATLAB
%! ## R2026b, on the vectorised path and on the blocked one for large inputs.
%! X = [1, 2; 4, 6; 0, 0];
%! assert_equal (pdist2 (X(1,:), X(2:3,:), 'minkowski', Inf), [4, 2]);
%! Y = repmat (X, 200, 1);
%! assert_equal (pdist2 (Y, X, 'minkowski', Inf), pdist2 (Y, X, 'chebychev'));
%!test
%! X = [1, 2; 4, 6; 0, 0];
%! D = pdist2 ([1, NaN; 4, 6; 0, 0], X, 'chebychev');
%! assert_equal (D, [NaN, NaN, NaN; 4, 0, 6; 2, 6, 0]);
%!test
%! X = [1, 2; 4, 6; 0, 0];
%! D = pdist2 ([1, NaN; 4, 6; 0, 0], X, 'minkowski', Inf);
%! assert_equal (D, [NaN, NaN, NaN; 4, 0, 6; 2, 6, 0]);
%!test
%! X = [1, 2; 4, 6; 0, 0];
%! D = pdist2 ([1, Inf; 4, 6; 0, Inf], X, 'chebychev');
%! assert_equal (D, [Inf, Inf, Inf; 4, 0, 6; Inf, Inf, Inf]);
%!test
%! D = pdist2 ([4, 6; 0, 0], [zeros(499,2); 1, NaN], 'chebychev');
%! assert_equal (isnan (D), [false(2,499), true(2,1)]);
%!test
%! ## Inf - Inf is NaN, and so is the distance, as for every other metric;
%! ## MATLAB R2024a passes over it and gives 1 for the first row.
%! D = pdist2 ([1, Inf; 1, -Inf; 1, 5], [0, Inf], 'chebychev');
%! assert_equal (D, [NaN; Inf; Inf]);
%!test
%! D = pdist2 ([1, Inf; 1, -Inf; 1, 5], [0, Inf], 'minkowski', Inf);
%! assert_equal (D, [NaN; Inf; Inf]);
%!test
%! D = pdist2 ([1, Inf; 1, -Inf; 1, 5], [0, Inf], 'euclidean');
%! assert_equal (D, [NaN; Inf; Inf]);
%!test
%! D = pdist2 ([0, Inf; 1, 1], [zeros(499,2); 1, Inf], 'chebychev');
%! assert_equal (isnan (D), [false(1,499), true; false(1,500)]);

## Test input validation
%!test
%! ## A row is never at a negative distance from itself.  For identical rows
%! ## the similarity can round a step above one, and one minus it is then
%! ## below zero, which no distance may be.  A distance a rounding step above
%! ## zero is kept, MATLAB returning one there too.
%! X = [-3, -3; -3, -3];
%! assert_equal (pdist2 (X, X, "cosine"), zeros (2));

%!test
%! ## Neither do the other two metrics built as one minus a similarity.
%! Y = [1, 2, 4; 2, 4, 8; -1, -2, -4];
%! for m = {"cosine", "correlation", "spearman"}
%!   D = pdist2 (Y, Y, m{1});
%!   assert_equal (any (D(:) < 0), false);
%! endfor

%!test
%! ## The clamp corrects the sign and leaves a NaN alone: a zero row has no
%! ## direction, so its cosine distance is undefined rather than zero, and
%! ## stays undefined.
%! Z = [0, 0; 1, 1];
%! D = pdist2 (Z, Z, "cosine");
%! assert_equal (isnan (D), [true, true; true, false]);
%! assert_equal (D(2,2) >= 0, true);

%!error<pdist2: too few input arguments.> pdist2 (1)
%!error<pdist2: X and Y must have equal number of columns.> ...
%! pdist2 (ones (4, 5), ones (4))
%!error<pdist2: X and Y must be 2 dimensional matrices.> ...
%! pdist2 (ones (4, 2, 3), ones (3, 2))
%!error<pdist2: missing value in optional name/value paired arguments.> ...
%! pdist2 (ones (3), ones (3), 'euclidean', 'Largest')
%!error<pdist2: missing value in optional name/value paired arguments.> ...
%! pdist2 (ones (3), ones (3), 'minkowski', 3, 'Largest')
%!error<pdist2: invalid NAME in optional pairs of arguments.> ...
%! pdist2 (ones (3), ones (3), 'minkowski', 3, 'large', 4)
%!error<pdist2: K must be a positive integer value.> ...
%! pdist2 (ones (3), ones (3), 'minkowski', 3, 'largest', 4.5)
%!error<pdist2: you can only specify either 'Smallest' or 'Largest'.> ...
%! pdist2 (ones (3), ones (3), 'minkowski', 3, 'Largest', 4, 'smallest', 5)
%!error<pdist2: 'Smallest' or 'Largest' must be specified to compute second output.> ...
%! [d, i] = pdist2 (ones (3), ones (3), 'minkowski', 3)
%!error<pdist2: DistParameter for standardized euclidean must be a vector of> ...
%! pdist2 (ones (3), ones (3), 'seuclidean', 3)
%!error<pdist2: DistParameter for standardized euclidean must be a nonnegative> ...
%! pdist2 (ones (3), ones (3), 'seuclidean', [1, -1, 3])
%!error<pdist2: DistParameter for mahalanobis distance must be a covariance> ...
%! pdist2 (ones (3), eye (3), 'mahalanobis', eye (2))
%!error<pdist2: covariance matrix for mahalanobis distance must be symmetric> ...
%! pdist2 (ones (3), eye (3), 'mahalanobis', ones (3))
%!error<pdist2: DistParameter for minkowski distance must be a positive scalar.> ...
%! pdist2 (ones (3), eye (3), 'minkowski', 0)
%!error<pdist2: DistParameter for minkowski distance must be a positive scalar.> ...
%! pdist2 (ones (3), eye (3), 'minkowski', -5)
%!error<pdist2: DistParameter for minkowski distance must be a positive scalar.> ...
%! pdist2 (ones (3), eye (3), 'minkowski', [1, 2])
%!error<pdist2: invalid function handle for distance metric.> ...
%! pdist2 (ones (3), ones (3), @(v,m) sqrt (repmat (v,rows (m),1)-m,2))
%!error<pdist2: custom distance function produces wrong output size.> ...
%! pdist2 (ones (3), ones (3), @(v,m) sqrt (sum (sumsq (repmat (v,rows (m),1)-m,2))))
