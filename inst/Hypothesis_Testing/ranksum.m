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
## @deftypefn  {statistics} {@var{p} =} ranksum (@var{x}, @var{y})
## @deftypefnx {statistics} {@var{p} =} ranksum (@var{x}, @var{y}, @var{alpha})
## @deftypefnx {statistics} {@var{p} =} ranksum (@var{x}, @var{y}, @var{alpha}, @var{Name}, @var{Value})
## @deftypefnx {statistics} {@var{p} =} ranksum (@var{x}, @var{y}, @var{Name}, @var{Value})
## @deftypefnx {statistics} {[@var{p}, @var{h}] =} ranksum (@var{x}, @var{y}, @dots{})
## @deftypefnx {statistics} {[@var{p}, @var{h}, @var{stats}] =} ranksum (@var{x}, @var{y}, @dots{})
##
## Wilcoxon rank sum test for equal medians.  This test is equivalent to a
## Mann-Whitney U-test.
##
## @code{@var{p} = ranksum (@var{x}, @var{y})} returns the p-value of a
## two-sided Wilcoxon rank sum test.  It tests the null hypothesis that two
## independent samples, in the vectors X and Y, come from continuous
## distributions with equal medians, against the alternative hypothesis that
## they are not.  @var{x} and @var{y} can have different lengths and the test
## assumes that they are independent.
##
## @code{ranksum} treats NaN in @var{x}, @var{y} as missing values.
## The two-sided p-value is computed by doubling the most significant one-sided
## value.
##
## @code{[@var{p}, @var{h}] = ranksum (@var{x}, @var{y})} also returns the
## result of the hypothesis test with @code{@var{h} = 1} indicating a rejection
## of the null hypothesis at the default alpha = 0.05 significance level, and
## @code{@var{h} = 0} indicating a failure to reject the null hypothesis at the
## same significance level.
##
## @code{[@var{p}, @var{h}, @var{stats}] = ranksum (@var{x}, @var{y})} also
## returns the structure @var{stats} with information about the test statistic.
## It contains the field @code{ranksum} with the value of the rank sum test
## statistic, and the field @code{zval} with the value of the z-statistic when
## computed with the "approximate" method, and empty otherwise.  The field is
## always there.  Two further fields, an Octave extension, hold the effect
## size: @code{RankBiserial}, the rank-biserial correlation, which is Cliff's
## delta, the share of pairs @math{(x_i, y_j)} with @math{x_i > y_j} less the
## share with @math{x_i < y_j}, and @code{RankBiserialCI}, its two-sided
## confidence interval at the level @math{100 (1 - alpha)} percent, whatever
## the tail.  Both are those of @code{meanEffectSize (@var{x}, @var{y},
## "Effect", "cliff")}: by default the interval is Cliff's, and the options
## @qcode{"ConfidenceIntervalType"}, @qcode{"bootstrap"} for a BCa bootstrap
## interval, @qcode{"NumBootstraps"} and @qcode{"Resampling"} are passed on to
## @code{meanEffectSize}.
##
## @code{[@dots{}] = ranksum (@var{x}, @var{y}, @var{alpha})} or alternatively
## @code{[@dots{}] = ranksum (@var{x}, @var{y}, "alpha", @var{alpha})} returns
## the result of the hypothesis test performed at the significance level ALPHA.
##
## @code{[@dots{}] = ranksum (@var{x}, @var{y}, "method", @var{M})} defines the
## computation method of the p-value specified in @var{M}, which can be "exact",
## "approximate", or "oldexact". @var{M} must be a single string.  When "method"
## is unspecified, the default is: "exact" when
## @code{min (length (@var{x}), length (@var{y})) < 10} and
## @code{length (@var{x}) + length (@var{y}) < 20}, otherwise the "approximate"
## method is used.
##
## @itemize
## @item
## "exact" method uses full enumeration for small total sample size (< 10),
## otherwise the network algorithm is used for larger samples.
## @item
## "approximate" uses normal approximation method for computing the p-value.
## @item
## "oldexact" uses full enumeration for any sample size.  Note, that this option
## can lead to out of memory error for large samples.  Use with caution!
## @end itemize
##
## @code{[@dots{}] = ranksum (@var{x}, @var{y}, "tail", @var{tail})} defines the
## type of test, which can be "both", "right", or "left".  @var{tail} must be a
## single string.
##
## @itemize
## @item
## "both" -- "medians are not equal" (two-tailed test, default)
## @item
## "right" -- "median of X is greater than median of Y" (right-tailed test)
## @item
## "left" -- "median of X is less than median of Y" (left-tailed test)
## @end itemize
##
## Note: the rank sum statistic is based on the smaller sample of vectors
## @var{x} and @var{y}.
##
## @seealso{signrank, kruskalwallis, meanEffectSize}
## @end deftypefn

function [p, h, stats] = ranksum(x, y, varargin)

  ## Check that x and y are vectors
  if ! isvector (x) || ! isvector (y)
     error ("ranksum: X and Y must be vectors.");
  endif
  ## Remove missing data and make column vectors
  x = x(! isnan (x))(:);
  y = y(! isnan (y))(:);
  if isempty (x)
    error ("ranksum: X holds no observation that is not missing.");
  endif
  if isempty (y)
    error ("ranksum: Y holds no observation that is not missing.");
  endif

  ## Check for extra input arguments
  alpha = 0.05;
  method = [];
  tail = 'both';
  citype = 'exact';
  nboot = 1000;
  resampling = 'pooled';
  ## Old syntax: ranksum (x, y, alpha)
  if nargin > 2 && isnumeric (varargin{1}) && isscalar (varargin{1})
    alpha = varargin{1};
    varargin(1) = [];
    if isnan (alpha) || alpha <= 0 || alpha >= 1
      error ("ranksum: ALPHA must be a scalar between 0 and 1.");
    endif
  endif
  ## Check for Name:Value pairs
  arg_pairs = length (varargin);
  if ! (int16 (arg_pairs / 2) == arg_pairs / 2)
    error ("ranksum: optional arguments must be in Name, Value pairs.");
  endif
  num_pair = 1;
  while (arg_pairs)
    name = varargin{num_pair};
    value = varargin{num_pair + 1};
    switch (lower (name))
      case 'alpha'
        alpha = value;
        if (! isnumeric (alpha) || ! isscalar (alpha) || isnan (alpha)
            || alpha <= 0 || alpha >= 1)
          error ("ranksum: 'alpha' must be a scalar between 0 and 1.");
        endif
      case 'method'
        method = value;
        if ! any (strcmpi (method, {'exact', 'approximate', 'oldexact'}))
          error (strcat ("ranksum: 'method' must be 'exact',", ...
                         " 'approximate' or 'oldexact'."));
        endif
        method = lower (method);
      case 'tail'
        tail = value;
        if ! any (strcmpi (tail, {'both', 'right', 'left'}))
          error ("ranksum: 'tail' must be 'both', 'right' or 'left'.");
        endif
        tail = lower (tail);
      case 'confidenceintervaltype'
        citype = value;
        if (! any (strcmpi (citype, {'exact', 'bootstrap'})))
          error (strcat ("ranksum: 'ConfidenceIntervalType' must be", ...
                         " 'exact' or 'bootstrap'."));
        endif
      case 'numbootstraps'
        nboot = value;
        if (! (isnumeric (nboot) && isreal (nboot) && isscalar (nboot)
               && isfinite (nboot) && nboot >= 1 && nboot == fix (nboot)))
          error ("ranksum: 'NumBootstraps' must be a positive integer.");
        endif
      case 'resampling'
        resampling = value;
        if (! any (strcmpi (resampling, {'pooled', 'stratified'})))
          error ("ranksum: 'Resampling' must be 'pooled' or 'stratified'.");
        endif
      otherwise
        error ("ranksum: invalid optional paired argument.");
    endswitch
    arg_pairs -= 2;
    num_pair += 2;
  endwhile

  ## Determine method
  nx = length (x);
  ny = length (y);
  ns = min (nx, ny);
  if isempty (method)
    if (ns < 10)  &&  ((nx + ny) < 20)
      method = 'exact';
    else
      method = 'approximate';
    endif
  endif

  ## Determine computational technique
  switch method
    case 'approximate'
      technique = 'approximation';
    case 'oldexact'
      technique = 'exact';
    case 'exact'
      if (nx + ny) < 10
        technique = 'exact';
      else
        technique = 'network_algorithm';
      endif
  endswitch

  ## No z-statistic exists for the exact test, so the field is reported empty
  ## rather than omitted, as R2026a does.
  zval = [];

  ## Compute the rank sum statistic based on the smaller sample
  if nx <= ny
    [ranks, tieadj] = tiedrank ([x; y]);
    x_y = true;
  else
    [ranks, tieadj] = tiedrank ([y; x]);
    x_y = false;
  endif
  srank = ranks(1:ns);
  ranksumstat = sum (srank);

  ## Calculate p-value according to selected technique
  switch technique
    case 'exact'
      allpos = nchoosek (ranks, ns);
      sumranks = sum (allpos, 2);
      np = size (sumranks, 1);
      switch tail
        case 'both'
          p_low = sum (sumranks <= ranksumstat) / np;
          p_high = sum (sumranks >= ranksumstat) / np;
          p = 2 * min (p_low, p_high);
          if p > 1
            p = 1;
          endif
        case 'right'
          if x_y
            p = sum (sumranks >= ranksumstat) / np;
          else
            p = sum (sumranks <= ranksumstat) / np;
          endif
        case 'left'
          if x_y
            p = sum (sumranks <= ranksumstat) / np;
          else
            p = sum (sumranks >= ranksumstat) / np;
          endif
      endswitch
    case 'network_algorithm'
      ## Calculate contingency table
      u = unique ([x; y]);
      ct = zeros (2, length (u));
      if x_y
        ct(1,:) = histc (x,u)';
        ct(2,:) = histc (y,u)';
      else
        ct(1,:) = histc (y,u)';
        ct(2,:) = histc (x,u)';
      endif
      ## Calculate weights for wmw test
      colsum = sum (ct,1);
      tmp = cumsum (colsum);
      weights = [0 tmp(1:end - 1)] + .5 * (1 + diff ([0 tmp]));
      ## Compute p-value using network algorithm for contingency tables
      [p_net, p_val] = exact2xkCT (ct, weights, ranksumstat);
      ## Check if p = NaN
      if any (isnan (p_net)) || any (isnan (p_val))
        p = NaN;
      else
        switch tail
          case 'both'
            p = 2 * p_net;
            if p > 1
              p = 1;
            endif
          case 'right'
            if x_y
              p = p_val(2) + p_val(3);
            else
              p = p_val(2) + p_val(1);
            endif
          case 'left'
            if x_y
              p = p_val(2) + p_val(1);
            else
              p = p_val(2) + p_val(3);
            endif
        endswitch
      endif
    case 'approximation'
      wmean = ns * (nx + ny + 1) / 2;
      tiescores = 2 * tieadj / ((nx + ny) * (nx + ny - 1));
      wvar  = nx * ny * ((nx + ny + 1) - tiescores) / 12;
      wc = ranksumstat - wmean;
      ## compute z-value, including continuity correction
      switch tail
        case 'both'
          z = (wc - 0.5 * sign (wc)) / sqrt (wvar);
          if ! x_y
            z = -z;
          endif
          p = 2 * normcdf (-abs (z));
        case 'right'
          if x_y
            z = (wc - 0.5) / sqrt (wvar);
          else
            z = -(wc + 0.5) / sqrt (wvar);
          endif
          p = normcdf (-z);
        case 'left'
          if x_y
            z = (wc + 0.5) / sqrt (wvar);
          else
            z = -(wc - 0.5) / sqrt (wvar);
          endif
          p = normcdf (z);
      endswitch
      zval = z;
  endswitch

  ## For additional output arguments
  if nargout > 1,
     h = (p <= alpha);
     if (nargout > 2)
       if x_y
         stats.ranksum = ranksumstat;
       else
         stats.ranksum = sum (ranks(ns+1:end));
       endif
       stats.zval = zval;
       ## The rank-biserial correlation is Cliff's delta
       T = meanEffectSize (x, y, 'Effect', 'cliff', 'Alpha', alpha, ...
                           'ConfidenceIntervalType', citype, ...
                           'NumBootstraps', nboot, 'Resampling', resampling);
       stats.RankBiserial = T.Effect;
       stats.RankBiserialCI = T.ConfidenceIntervals;
     endif
  endif
endfunction

## testing against mileage data and results from Matlab
%!test
%! mileage = [33.3, 34.5, 37.4; 33.4, 34.8, 36.8; ...
%!            32.9, 33.8, 37.6; 32.6, 33.4, 36.6; ...
%!            32.5, 33.7, 37.0; 33.0, 33.9, 36.7];
%! [p,h,stats] = ranksum (mileage(:,1),mileage(:,2));
%! assert_equal (p, 0.004329004329004329, 1e-14);
%! assert_equal (h, true);
%! assert_equal (stats.ranksum, 21.5);
%!test
%! year1 = [51 52 62 62 52 52 51 53 59 63 59 56 63 74 68 86 82 70 69 75 73 ...
%!          49 47 50 60 59 60 62 61 71]';
%! year2 = [54 53 64 66 57 53 54 54 62 66 59 59 67 76 75 86 82 67 74 80 75 ...
%!          54 50 53 62 62 62 72 60 67]';
%! [p,h,stats] = ranksum (year1, year2, 'alpha', 0.01, 'tail', 'left');
%! assert_equal (p, 0.1270832752950605, 1e-14);
%! assert_equal (h, false);
%! assert_equal (stats.ranksum, 837.5);
%! assert_equal (stats.zval, -1.140287483634606, 1e-14);
%! [p,h,stats] = ranksum (year1, year2, 'alpha', 0.01, 'tail', 'left', ...
%!                       'method', 'exact');
%! assert_equal (p, 0.127343916432862, 1e-14);
%! assert_equal (h, false);
%! assert_equal (stats.ranksum, 837.5);

%!test  # zval field always present, empty for the exact method
%! x = 1:8;
%! y = 9:16;
%! [p, h, stats] = ranksum (x, y);
%! assert_equal (fieldnames (stats), {'ranksum'; 'zval'; 'RankBiserial'; ...
%!                                    'RankBiserialCI'});
%! assert_equal (isempty (stats.zval), true);

%!test  # zval is second for the approximate method too
%! x = 1:8;
%! y = 9:16;
%! [p, h, stats] = ranksum (x, y, 'method', 'approximate');
%! assert_equal (fieldnames (stats), {'ranksum'; 'zval'; 'RankBiserial'; ...
%!                                    'RankBiserialCI'});
%! assert_equal (stats.zval, -3.3082, 1e-4);
%!test
%! ## Effect size against the R package effectsize 1.0.3, rank_biserial
%! m1 = [33.3, 33.4, 32.9, 32.6, 32.5, 33.0];
%! m2 = [34.5, 34.8, 33.8, 33.4, 33.7, 33.9];
%! [~, ~, stats] = ranksum (m1, m2);
%! assert_equal (stats.RankBiserial, -0.97222222222222232, -1e-14);
%! T = meanEffectSize (m1, m2, 'Effect', 'cliff');
%! assert_equal (stats.RankBiserialCI, T.ConfidenceIntervals);
%!test
%! year1 = [51 52 62 62 52 52 51 53 59 63 59 56 63 74 68 86 82 70 69 75 73 ...
%!          49 47 50 60 59 60 62 61 71]';
%! year2 = [54 53 64 66 57 53 54 54 62 66 59 59 67 76 75 86 82 67 74 80 75 ...
%!          54 50 53 62 62 62 72 60 67]';
%! [~, ~, stats] = ranksum (year1, year2, 'alpha', 0.1);
%! assert_equal (stats.RankBiserial, -0.17222222222222228, -1e-14);
%! T = meanEffectSize (year1, year2, 'Effect', 'cliff', 'Alpha', 0.1);
%! assert_equal (stats.RankBiserialCI, T.ConfidenceIntervals);
%!test
%! rand ('state', 1);
%! [~, ~, stats] = ranksum ([1, 3, 4, 7, 8], [2, 5, 6, 9, 10, 11], ...
%!                          'ConfidenceIntervalType', 'bootstrap', ...
%!                          'NumBootstraps', 200, 'Resampling', 'stratified');
%! ci = stats.RankBiserialCI;
%! assert_equal ([ci(1) <= ci(2), ci(1) >= -1, ci(2) <= 1], true (1, 3));
%!test
%! x = [1, 3, 4, 7, 8];
%! y = [2, 5, 6, 9, 10, 11];
%! for method = {'exact', 'approximate', 'oldexact'}
%!   for tail = {'both', 'left', 'right'}
%!     [p, h, stats] = ranksum (x, y, 'method', method{1}, 'tail', tail{1});
%!     [P, H, STATS] = ranksum (x, y, 'method', upper (method{1}), ...
%!                              'tail', upper (tail{1}));
%!     assert_equal ({P, H, STATS}, {p, h, stats});
%!   endfor
%! endfor

%!error<ranksum: 'ConfidenceIntervalType' must be 'exact' or 'bootstrap'.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 'ConfidenceIntervalType', 'none')
%!error<ranksum: 'NumBootstraps' must be a positive integer.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 'NumBootstraps', 0)
%!error<ranksum: 'Resampling' must be 'pooled' or 'stratified'.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 'Resampling', 'foo')
%!error<ranksum: X and Y must be vectors.> ranksum ([1, 2; 3, 4], [1, 2, 3])
%!error<ranksum: X holds no observation that is not missing.> ...
%! ranksum ([NaN, NaN], [1, 2, 3])
%!error<ranksum: Y holds no observation that is not missing.> ...
%! ranksum ([1, 2, 3], NaN)
%!error<ranksum: ALPHA must be a scalar between 0 and 1.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 1.5)
%!error<ranksum: optional arguments must be in Name, Value pairs.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 'tail')
%!error<ranksum: invalid optional paired argument.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 'Tial', 'left')
%!error<ranksum: invalid optional paired argument.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 'alpha', 0.1, 5, 'left')
%!error<ranksum: 'alpha' must be a scalar between 0 and 1.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 'alpha', 0)
%!error<ranksum: 'alpha' must be a scalar between 0 and 1.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 'alpha', [0.1, 0.2])
%!error<ranksum: 'method' must be 'exact', 'approximate' or 'oldexact'.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 'method', 'foo')
%!error<ranksum: 'tail' must be 'both', 'right' or 'left'.> ...
%! ranksum ([1, 2, 3], [4, 5, 6], 'tail', 'up')
