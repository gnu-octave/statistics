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
## @deftypefn  {statistics} {[@var{f}, @var{x}] =} ecdf (@var{y})
## @deftypefnx {statistics} {[@var{f}, @var{x}, @var{flo}, @var{fup}] =} ecdf (@var{y})
## @deftypefnx {statistics} {} ecdf (@dots{})
## @deftypefnx {statistics} {} ecdf (@var{ax}, @dots{})
## @deftypefnx {statistics} {[@dots{}] =} ecdf (@var{y}, @var{name}, @var{value}, @dots{})
## @deftypefnx {statistics} {[@dots{}] =} ecdf (@var{ax}, @var{y}, @var{name}, @var{value}, @dots{})
##
## Empirical (Kaplan-Meier) cumulative distribution function.
##
## @code{[@var{f}, @var{x}] = ecdf (@var{y})} calculates the Kaplan-Meier
## estimate of the cumulative distribution function (cdf), also known as the
## empirical cdf.  @var{y} is a vector of data values.  @var{f} is a vector of
## values of the empirical cdf evaluated at @var{x}.
##
## @code{[@var{f}, @var{x}, @var{flo}, @var{fup}] = ecdf (@var{y})} also returns
## lower and upper confidence bounds for the cdf.  These bounds are calculated
## using Greenwood's formula, and are not simultaneous confidence bounds.
##
## @code{ecdf (@dots{})} without output arguments produces a plot of the
## empirical cdf.
##
## @code{ecdf (@var{ax}, @dots{})} plots into existing axes @var{ax}.
##
## @code{[@dots{}] = ecdf (@var{y}, @var{name}, @var{value}, @dots{})} specifies
## additional parameter name/value pairs chosen from the following:
##
## @multitable @columnfractions 0.20 0.8
## @headitem @var{name} @tab @var{value}
## @item "censoring" @tab A boolean vector of the same size as Y that is 1 for
## observations that are right-censored and 0 for observations that are observed
## exactly.  Default is all observations observed exactly.
##
## @item "frequency" @tab A vector of the same size as Y containing non-negative
## integer counts.  The jth element of this vector gives the number of times the
## jth element of Y was observed.  Default is 1 observation per Y element.
##
## @item "alpha" @tab A value @var{alpha} between 0 and 1 specifying the
## significance level.  Default is 0.05 for 5% significance.
##
## @item "function" @tab The type of function returned as the F output argument,
## chosen from "cdf" (the default), "survivor", or "cumulative hazard".
##
## @item "bounds" @tab Either "on" to include bounds or "off" (the default) to
## omit them.  Used only for plotting.
## @end multitable
##
## Type @code{demo ecdf} to see examples of usage.
##
## @seealso{cdfplot, ecdfhist}
## @end deftypefn

function [Fout, x, Flo, Fup] = ecdf (y, varargin)

  ## Check for valid input arguments
  narginchk (1, Inf);
  ## Parse input arguments
  ax = [];
  if (isscalar (y) && isaxes (y))
    ax = y;
    y = [];
    if (! isempty (varargin))
      y = varargin{1};
      varargin(1) = [];
    endif
  endif
  if (! isvector (y) || ! isreal (y))
    error ("ecdf: Y must be a vector of real numbers.");
  endif
  if (mod (numel (varargin), 2) != 0 || ! iscellstr (varargin(1:2:end)))
    error ("ecdf: optional parameters must be in name/value pairs.");
  endif
  ## Make y a column vector
  x = y(:);
  ## Add defaults
  cens = zeros (size (x));
  freq = ones (size (x));
  alpha = 0.05;
  fname = 'cdf';
  bound = 'off';
  ## Check for remaining varargins and parse extra parameters
  prop = varargin;
  while (! isempty (prop))
    switch (lower (prop{1}))
      case 'censoring'
        cens = prop{2};
        ## Check for valid input
        if (! isequal (size (x), size (cens)))
          error ("ecdf: censoring data mismatch Y vector.");
        endif
        ## Make double in case censoring data is logical
        if (islogical (cens))
          cens = double (cens);
        endif
      case 'frequency'
        freq = prop{2};
        ## Check for valid input
        if (! isequal (size (x), size (freq)))
          error ("ecdf: frequency data mismatch Y vector.");
        endif
        ## Make double in case frequency data is logical
        if (islogical (freq))
          freq = double (freq);
        endif
      case 'alpha'
        alpha = prop{2};
        ## Check for valid alpha value
        if (! (isnumeric (alpha) && isreal (alpha) && isscalar (alpha)
               && alpha > 0 && alpha < 1))
          error ("ecdf: alpha must be a numeric scalar in the range (0,1).");
        endif
      case 'function'
        fname = prop{2};
        ## Check for valid function name option
        if (sum (strcmpi (fname, {'cdf', 'survivor', 'cumulative hazard'})) < 1)
          error ("ecdf: wrong function name.");
        endif
        fname = lower (fname);
      case 'bounds'
        bound = prop{2};
        ## Check for valid bounds option
        if (! (strcmpi (bound, 'off') || strcmpi (bound, 'on')))
          error ("ecdf: wrong bounds.");
        endif
      otherwise
        error ("ecdf: unknown option %s", prop{1});
    endswitch
    prop = prop(3:end);
  endwhile
  ## Remove NaNs from data
  rn = ! isnan (x) & ! isnan (cens) & freq > 0;
  x = x(rn);
  if (length (x) == 0)
    error ("ecdf: not enough data.");
  endif
  cens = cens(rn);
  freq = freq(rn);
  ## Sort data in ascending order
  [x, sr] = sort (x);
  cens = cens(sr);
  freq = freq(sr);
  ## Keep class for data (single | double)
  if (isa (x, 'single'))
    freq = single (freq);
  endif
  ## Calculate cumulative frequencies
  tcfreq = cumsum (freq);
  ocfreq = cumsum (freq .* ! cens);
  x_diff = (diff (x) == 0);
  if (any (x_diff))
    x(x_diff) = [];
    tcfreq(x_diff) = [];
    ocfreq(x_diff) = [];
  endif
  max_count = tcfreq(end);
  ## Get Deaths and Number at Risk for each unique X
  Death = [ocfreq(1); diff(ocfreq)];
  NRisk = max_count - [0; tcfreq(1:end-1)];
  ## Remove no Death observations
  x = x(Death > 0);
  NRisk = NRisk(Death > 0);
  Death = Death(Death > 0);
  ## Estimate function
  switch (fname)
    case 'cdf'
      S = cumprod (1 - Death ./ NRisk);
      Fun_x = 1 - S;
      Fzero = 0;
      fdisp = 'F(x)';
    case 'survivor'
      S = cumprod (1 - Death ./ NRisk);
      Fun_x = S;
      Fzero = 1;
      fdisp = 'S(x)';
    case 'cumulative hazard'
      Fun_x = cumsum (Death ./ NRisk);
      Fzero = 0;
      fdisp = 'H(x)';
  endswitch
  ## Check for remaining non-censored data and add a starting value
  if (! isempty (Death))
    x = [min(y); x];
    F = [Fzero; Fun_x];
  else
    warning ("ecdf: No Death in data");
    F = Fun_x;
  endif
  ## Calculate lower and upper confidence bounds if requested
  if (nargout > 2 || (nargout == 0 && strcmpi (bound, 'on')))
    switch (fname)
      case {'cdf', 'survivor'}
        se = NaN (size (Death));
        if (! isempty (Death))
          if (NRisk(end) == Death(end))
            t = 1:length (NRisk) - 1;
          else
            t = 1:length (NRisk);
          endif
          se(t) = S(t) .* sqrt (cumsum (Death(t) ./ ...
                  (NRisk(t) .* (NRisk(t) - Death(t)))));
        endif
      case 'cumulative hazard'
        se = sqrt (cumsum (Death ./ (NRisk .* NRisk)));
    endswitch
    ## Calculate confidence limits
    if (! isempty (se))
      z_a = - norminv (alpha / 2);
      h_w = z_a * se;
      Flo = max (0, Fun_x - h_w);
      Flo(isnan (h_w)) = NaN;
      switch (fname)
        case {'cdf', 'survivor'}
          Fup = min (1, Fun_x + h_w);
          Fup(isnan (h_w)) = NaN;
        case 'cumulative hazard'
          Fup = Fun_x + h_w;
      endswitch
      Flo = [NaN; Flo];
      Fup = [NaN; Fup];
    else
      Flo = [];
      Fup = [];
    endif
  else
    Flo = [];
    Fup = [];
  endif
  ## Plot stairs if no output is requested
  if (nargout == 0)
    if (isempty (ax))
      ax = newplot ();
    endif
    h = stairs (ax, x , [F, Flo, Fup]);
    xlabel (ax, 'x');
    ylabel (ax, fdisp);
    title (ax, 'ecdf');
  else
    Fout = F;
  endif
endfunction

%!demo
%! rande ('state', 42);
%! y = exprnd (10, 50, 1);    ## random failure times are exponential(10)
%! d = exprnd (20, 50, 1);    ## drop-out times are exponential(20)
%! t = min (y, d);            ## we observe the minimum of these times
%! censored = (y > d);        ## we also observe whether the subject failed
%!
%! ## Calculate and plot the empirical cdf and confidence bounds
%! [f, x, flo, fup] = ecdf (t, 'censoring', censored);
%! stairs (x, f);
%! hold on;
%! stairs (x, flo, 'r:'); stairs (x, fup, 'r:');
%!
%! ## Superimpose a plot of the known true cdf
%! xx = 0:.1:max (t); yy = 1 - exp (-xx / 10); plot (xx, yy, 'g-');
%! hold off;

%!demo
%! rande ('state', 42);
%! R = wblrnd (100, 2, 100, 1);
%! ecdf (R, 'Function', 'survivor', 'Alpha', 0.01, 'Bounds', 'on');
%! hold on
%! x = 1:1:250;
%! wblsurv = 1 - cdf ('weibull', x, 100, 2);
%! plot (x, wblsurv, 'g-', 'LineWidth', 2)
%! legend ('Empirical survivor function', 'Lower confidence bound', ...
%!         'Upper confidence bound', 'Weibull survivor function', ...
%!         'Location', 'northeast');
%! hold off

## Test input validation
%!error<ecdf: Y must be a vector of real numbers.> ecdf (ones (2))
%!error<ecdf: Y must be a vector of real numbers.> ecdf ([3, 2, 4, 3+2i, 5])
%!error<ecdf: Y must be a vector of real numbers.> ...
%! ecdf (ones (2), 'Alpha', 0.05)
%!error<ecdf: Y must be a vector of real numbers.> ...
%! ecdf ([3, 2, 4, 3+2i, 5], 'Alpha', 0.05)
%!error<ecdf: Y must be a vector of real numbers.> ecdf ([], 'Alpha', 0.05)
%!error<ecdf: optional parameters must be in name/value pairs.> ...
%! ecdf ([2, 3, 4], 'Alpha')
%!error<ecdf: optional parameters must be in name/value pairs.> ...
%! ecdf ([2, 3, 4], 'Alpha', 0.05, 'Bounds')
%!error<ecdf: optional parameters must be in name/value pairs.> ...
%! ecdf ([2, 3, 4], 5, 6)
%!error<ecdf: censoring data mismatch Y vector.> ...
%! ecdf ([2, 3, 4], 'Censoring', [0; 1])
%!error<ecdf: frequency data mismatch Y vector.> ...
%! ecdf ([2, 3, 4], 'Frequency', [1; 2])
%!error<ecdf: alpha must be a numeric scalar in the range \(0,1\).> ...
%! ecdf ([2, 3, 4], 'Alpha', 0)
%!error<ecdf: alpha must be a numeric scalar in the range \(0,1\).> ...
%! ecdf ([2, 3, 4], 'Alpha', 1)
%!error<ecdf: alpha must be a numeric scalar in the range \(0,1\).> ...
%! ecdf ([2, 3, 4], 'Alpha', NaN)
%!error<ecdf: alpha must be a numeric scalar in the range \(0,1\).> ...
%! ecdf ([2, 3, 4], 'Alpha', 0.05+0.01i)
%!error<ecdf: alpha must be a numeric scalar in the range \(0,1\).> ...
%! ecdf ([2, 3, 4], 'Alpha', [0.05, 0.1])
%!error<ecdf: alpha must be a numeric scalar in the range \(0,1\).> ...
%! ecdf ([2, 3, 4], 'Alpha', '0.05')
%!error<ecdf: wrong function name.> ...
%! ecdf ([2, 3, 4], 'Function', 'pdf')
%!error<ecdf: wrong bounds.> ...
%! ecdf ([2, 3, 4], 'Bounds', 'yes')
%!error<ecdf: unknown option Tail> ...
%! ecdf ([2, 3, 4], 'Tail', 0.51)
%!error<ecdf: not enough data.> ecdf ([NaN, NaN, NaN])

## Test output against MATLAB results
%!test
%! hf = figure ('visible', 'off');
%! unwind_protect
%!   x = [2, 3, 4, 3, 5, 4, 6, 5, 8, 3, 7, 8, 9, 0];
%!   [F, x, Flo, Fup] = ecdf (x);
%!   F_out = [0; 0.0714; 0.1429; 0.3571; 0.5; 0.6429; 0.7143; 0.7857; 0.9286; 1];
%!   assert_equal (F, F_out, ones (10,1) * 1e-4);
%!   x_out = [0 0 2 3 4 5 6 7 8 9]';
%!   assert_equal (x, x_out);
%!   Flo_out = [NaN, 0, 0, 0.1061, 0.2381, 0.3919, 0.4776, 0.5708, 0.7937, NaN]';
%!   assert_equal (Flo, Flo_out, ones (10,1) * 1e-4);
%!   Fup_out = [NaN, 0.2063, 0.3262, 0.6081, 0.7619, 0.8939, 0.9509, 1, 1, NaN]';
%!   assert_equal (Fup, Fup_out, ones (10,1) * 1e-4);
%! unwind_protect_cleanup
%!   close (hf);
%! end_unwind_protect
%!test
%! hf = figure ('visible', 'off');
%! unwind_protect
%!   x = [2, 3, 4, 3, 5, 4, 6, 5, 8, 3, 7, 8, 9, 0];
%!   ecdf (x);
%! unwind_protect_cleanup
%!   close (hf);
%! end_unwind_protect
%!test  # the function name in any letter case
%! F = ecdf ([1, 2, 3, 4], 'Function', 'Survivor');
%! assert_equal (F, [1; 0.75; 0.5; 0.25; 0], 1e-15);
%! F = ecdf ([1, 2, 3, 4], 'Function', 'Cumulative Hazard');
%! assert_equal (F, [0; 1/4; 7/12; 13/12; 25/12], 1e-15);
%!test  # Y of a single 0 is data, not a graphics handle
%! [F, x] = ecdf (0, 'Alpha', 0.05);
%! assert_equal (F, [0; 1]);
%! assert_equal (x, [0; 0]);
%!test  # options after the axes
%! hf = figure ('visible', 'off');
%! unwind_protect
%!   ax = axes ('parent', hf);
%!   ecdf (ax, [2, 3, 4], 'Bounds', 'on');
%!   assert_equal (numel (get (ax, 'children')), 3);
%! unwind_protect_cleanup
%!   close (hf);
%! end_unwind_protect
%!test  # the title goes to the given axes, in another figure too
%! hf1 = figure ('visible', 'off');
%! hf2 = figure ('visible', 'off');
%! unwind_protect
%!   ax1 = axes ('parent', hf1);
%!   ax2 = axes ('parent', hf2);
%!   ecdf (ax1, [2, 3, 4]);
%!   assert_equal (get (get (ax1, 'title'), 'string'), 'ecdf');
%!   assert_equal (isempty (get (get (ax2, 'title'), 'string')), true);
%! unwind_protect_cleanup
%!   close (hf1);
%!   close (hf2);
%! end_unwind_protect
