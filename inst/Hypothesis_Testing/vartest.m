## Copyright (C) 2014 Tony Richardson <richardson.tony@gmail.com>
## Copyright (C) 2022 Andreas Bertsatos <abertsatos@biol.uoa.gr>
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
## @deftypefn  {statistics} {@var{h} =} vartest (@var{x}, @var{v})
## @deftypefnx {statistics} {@var{h} =} vartest (@var{x}, @var{v}, @var{name}, @var{value})
## @deftypefnx {statistics} {[@var{h}, @var{pval}] =} vartest (@dots{})
## @deftypefnx {statistics} {[@var{h}, @var{pval}, @var{ci}] =} vartest (@dots{})
## @deftypefnx {statistics} {[@var{h}, @var{pval}, @var{ci}, @var{stats}] =} vartest (@dots{})
##
## One-sample test of variance.
##
## @code{@var{h} = vartest (@var{x}, @var{v})} performs a chi-square test of the
## hypothesis that the data in the vector @var{x} come from a normal
## distribution with variance @var{v}, against the alternative that @var{x}
## comes from a normal distribution with a different variance.  The result is
## @var{h} = 0 if the null hypothesis ("variance is V") cannot be rejected at
## the 5% significance level, or @var{h} = 1 if the null hypothesis can be
## rejected at the 5% level.
##
## @var{x} may also be a matrix or an N-D array.  For matrices, @code{vartest}
## performs separate tests along each column of @var{x}, and returns a vector of
## results.  For N-D arrays, @code{vartest} works along the first non-singleton
## dimension of @var{x}, and for a scalar @var{x} along the first dimension.
## @var{v} must be a scalar.
##
## @code{vartest} treats NaNs as missing values, and ignores them.  A group
## with fewer than two valid values gives no estimate of the variance, so its
## @var{h} and @var{pval} are NaN whatever the tail.  MATLAB returns NaN only
## for the right-tailed test, and a definite result for the other two.
##
## @code{[@var{h}, @var{pval}] = vartest (@dots{})} returns the p-value.  That
## is the probability of observing the given result, or one more extreme, by
## chance if the null hypothesis true.
##
## @code{[@var{h}, @var{pval}, @var{ci}] = vartest (@dots{})} returns a
## 100 * (1 - @var{alpha})% confidence interval for the true variance.
##
## @code{[@var{h}, @var{pval}, @var{ci}, @var{stats}] = vartest (@dots{})}
## returns a structure with the following fields:
##
## @multitable @columnfractions 0.2 0.75
## @item @qcode{chisqstat} @tab the value of the test statistic
## @item @qcode{df} @tab the degrees of freedom of the test
## @end multitable
##
## @code{[@dots{}] = vartest (@dots{}, @var{name}, @var{value}), @dots{}}
## specifies one or more of the following name/value pairs:
##
## @multitable @columnfractions 0.2 0.75
## @headitem Name @tab Value
## @item @qcode{'alpha'} @tab the significance level. Default is 0.05.
##
## @item @qcode{'dim'} @tab dimension to work along a matrix or an N-D
## array.
##
## @item @qcode{'tail'} @tab a string specifying the alternative hypothesis
## @end multitable
## @multitable @columnfractions 0.15 0.75
## @item @qcode{'both'} @tab variance is not @var{v} (two-tailed, default)
## @item @qcode{'left'} @tab variance is less than @var{v} (left-tailed)
## @item @qcode{'right'} @tab variance is greater than @var{v}
## (right-tailed)
## @end multitable
##
## @seealso{ttest, ztest, kstest}
## @end deftypefn

function [h, pval, ci, stats] = vartest (x, v, varargin)

  ## Validate input arguments
  if (nargin < 2)
    error ("vartest: too few input arguments.");
  endif
  if (! isscalar (v) || ! isnumeric (v) || ! isreal (v) || v < 0)
    error ("vartest: invalid value for variance.");
  endif
  ## Add defaults
  alpha = 0.05;
  tail = 'both';
  dim = [];
  if (nargin > 2 && mod (numel (varargin(:)), 2) == 0)
    for idx = 3:2:nargin
      name = varargin{idx-2};
      value = varargin{idx-1};
      switch (lower (name))
        case 'alpha'
          alpha = value;
          if (! isscalar (alpha) || ! isnumeric (alpha) || ...
                alpha <= 0 || alpha >= 1)
            error ("vartest: invalid value for alpha.");
          endif
        case 'tail'
          tail = value;
          if (! any (strcmpi (tail, {'both', 'left', 'right'})))
            error ("vartest: invalid value for tail.");
          endif
        case 'dim'
          dim = value;
          if (! isscalar (dim) || ! ismember (dim, 1:ndims (x)))
            error ("vartest: invalid value for operating dimension.");
          endif
        otherwise
          error ("vartest: invalid name for optional arguments.");
      endswitch
    endfor
  elseif (nargin > 2 && mod (numel (varargin(:)), 2) != 0)
    error ("vartest: optional arguments must be in name/value pairs.");
  endif
  ## Figure out which dimension mean will work along
  if (isempty (dim))
    dim = find (size (x) != 1, 1);
    if (isempty (dim))
      dim = 1;
    endif
  endif
  ## Replace all NaNs with zeros
  is_nan = isnan (x);
  x_dims = ndims (x);
  x(is_nan) = 0;
  ## Find sample size for each group (if more than one)
  if (any (is_nan(:)))
    sz = sum (! is_nan, dim);
  else
    sz = size (x, dim);
  endif
  ## Find degrees of freedom for each group (if more than one)
  df = max (sz - 1, 0);
  ## Calculate mean for each group (if more than one)
  x_mean = sum (x, dim) ./ max (1, sz);
  ## Center data
  if (isscalar (x_mean))
    x_centered = x - x_mean;
  else
    rep = ones (1, x_dims);
    rep(dim) = size (x, dim);
    x_centered = x - repmat (x_mean, rep);
  endif
  ## Replace all NaNs with zeros
  x_centered(is_nan) = 0;
  ## Calculate chi-square statistic
  sumsq = sum (abs (x_centered) .^ 2, dim);
  if (v > 0)
    chisqstat = sumsq ./ v;
  else
    chisqstat = Inf (size (sumsq));
    chisqstat(sumsq == 0) = NaN;
  endif
  ## Calculate p-value for the test and confidence intervals (if requested)
  if (strcmpi (tail, 'both'))
    pval = chi2cdf (chisqstat, df);
    pval = 2 * min (pval, 1 - pval);
    if (nargout > 2)
      ci = cat (dim, sumsq ./ chi2inv (1 - alpha / 2, df), ...
                     sumsq ./ chi2inv (alpha / 2, df));
    endif
  elseif (strcmpi (tail, 'right'))
    pval = gammainc (chisqstat / 2, df / 2, 'upper');
    if (nargout > 2)
      ci = cat (dim, sumsq ./ chi2inv (1 - alpha, df), Inf (size (pval)));
    endif
  elseif (strcmpi (tail, 'left'))
    pval = chi2cdf (chisqstat, df);
    if (nargout > 2)
      ci = cat (dim, zeros (size (pval)), sumsq ./ chi2inv (alpha, df));
    endif
  endif
  ## No variance can be estimated from fewer than two valid values
  pval(df == 0) = NaN;
  ## Determine the test outcome
  h = double (pval < alpha);
  h(isnan (pval)) = NaN;
  ## Create stats output structure (if requested)
  if (nargout > 3)
    stats = struct ('chisqstat', chisqstat, 'df', df);
  endif

endfunction

## Test input validation
%!error<vartest: too few input arguments.> vartest ();
%!error<vartest: invalid value for variance.> vartest ([1, 2, 3, 4], -0.5);
%!error<vartest: invalid value for alpha.> ...
%! vartest ([1, 2, 3, 4], 1, 'alpha', 0);
%!error<vartest: invalid value for alpha.> ...
%! vartest ([1, 2, 3, 4], 1, 'alpha', 1.2);
%!error<vartest: invalid value for alpha.> ...
%! vartest ([1, 2, 3, 4], 1, 'alpha', 'val');
%!error<vartest: invalid value for tail.>  ...
%! vartest ([1, 2, 3, 4], 1, 'tail', 'val');
%!error<vartest: invalid value for tail.>  ...
%! vartest ([1, 2, 3, 4], 1, 'alpha', 0.01, 'tail', 'val');
%!error<vartest: invalid value for operating dimension.> ...
%! vartest ([1, 2, 3, 4], 1, 'dim', 3);
%!error<vartest: invalid value for operating dimension.> ...
%! vartest ([1, 2, 3, 4], 1, 'alpha', 0.01, 'tail', 'both', 'dim', 3);
%!error<vartest: invalid name for optional arguments.> ...
%! vartest ([1, 2, 3, 4], 1, 'alpha', 0.01, 'tail', 'both', 'badoption', 3);
%!error<vartest: optional arguments must be in name/value pairs.> ...
%! vartest ([1, 2, 3, 4], 1, 'alpha', 0.01, 'tail');
## Test results
%!test
%! load carsmall
%! [h, pval, ci] = vartest (MPG, 7^2);
%! assert_equal (h, 1);
%! assert_equal (pval, 0.04335086742174443, 1e-14);
%! assert_equal (ci, [49.397; 88.039], 1e-3);
%!test
%! load carsmall
%! [h, pval, ci] = vartest (MPG, 7^2, 'tail', 'left');
%! assert_equal (h, 0);
%! assert_equal (pval, 0.978324566289128, 1e-14);
%! assert_equal (ci, [0; 83.685], 1e-3);
%!test
%! load carsmall
%! [h, pval, ci] = vartest (MPG, 7^2, 'tail', 'right');
%! assert_equal (h, 1);
%! assert_equal (pval, 0.021675433710872, 1e-14);
%! assert_equal (ci, [51.543; Inf], 1e-3);
%!test
%! [h, pval, ci, stats] = vartest ([NaN, NaN, NaN], 1, 'tail', 'right');
%! assert_equal (h, NaN);
%! assert_equal (pval, NaN);
%! assert_equal (ci, [NaN, Inf]);
%! assert_equal (stats.df, 0);
%!test
%! x = [5, 1; NaN, 2; NaN, 4];
%! [h, pval, ci, stats] = vartest (x, 1, 'tail', 'right');
%! assert_equal (h, [NaN, 0]);
%! assert_equal (pval, [NaN, 0.096972], 1e-6);
%! assert_equal (ci, [NaN, 0.778886; Inf, Inf], 1e-6);
%! assert_equal (stats.df, [0, 2]);
%!test
%! x = [5, NaN; 1, 2];
%! [h, pval, ci, stats] = vartest (x, 1, 'dim', 2, 'tail', 'right');
%! assert_equal (h, [NaN; 0]);
%! assert_equal (pval, [NaN; 0.4795], 1e-6);
%! assert_equal (ci, [NaN, Inf; 0.130159, Inf], 1e-6);
%! assert_equal (stats.df, [0; 1]);
%!test
%! [h, pval, ci, stats] = vartest ([5, NaN, NaN], 0, 'tail', 'right');
%! assert_equal (h, NaN);
%! assert_equal (pval, NaN);
%! assert_equal (ci, [NaN, Inf]);
%! assert_equal (stats.df, 0);
%!test
%! [h, pval, ci, stats] = vartest ([5, NaN, NaN], 1, 'tail', 'both');
%! assert_equal (h, NaN);
%! assert_equal (pval, NaN);
%! assert_equal (ci, [NaN, NaN]);
%! assert_equal (stats.df, 0);
%!test
%! [h, pval, ci, stats] = vartest ([5, NaN, NaN], 1, 'tail', 'left');
%! assert_equal (h, NaN);
%! assert_equal (pval, NaN);
%! assert_equal (ci, [0, NaN]);
%! assert_equal (stats.df, 0);
%!test
%! x = [5, 1; NaN, 2; NaN, 4];
%! [h, pval, ci, stats] = vartest (x, 1);
%! assert_equal (h, [NaN, 0]);
%! assert_equal (pval, [NaN, 0.1939], 1e-4);
%! assert_equal (ci, [NaN, 0.6325; NaN, 92.1617], 1e-4);
%! assert_equal (stats.chisqstat, [0, 4.6667], 1e-4);
%!test
%! [h, pval, ci, stats] = vartest (5, 1);
%! assert_equal (h, NaN);
%! assert_equal (pval, NaN);
%! assert_equal (ci, [NaN; NaN]);
%! assert_equal (stats.df, 0);
%!test
%! [h, pval, ci] = vartest (5, 1, 'tail', 'right');
%! assert_equal (h, NaN);
%! assert_equal (pval, NaN);
%! assert_equal (ci, [NaN; Inf]);
