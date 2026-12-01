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
## @deftypefn {Private Function} {@var{I} =} mutualInfo (@var{a}, @var{acat}, @var{b}, @var{bcat}, @var{g}, @var{w}, @var{Prior}, @var{UseMissing})
## Estimate the mutual information of two variables, in nats.
##
## @var{a} and @var{b} are column vectors, NaN where missing; @var{acat} and
## @var{bcat} say whether each is categorical, holding category codes 1, 2,
## @dots{}, or continuous.  @var{g} holds the class index of each observation
## and @var{w} its weight; when @var{Prior} is not empty, the weights are
## scaled within each class so that the class carries its prior.  The weights
## are then scaled to sum to the number of observations used.  Unless
## @var{UseMissing} is true, the observations missing either variable are
## left out; when it is, the missing values of a categorical variable are one
## more category and those of a continuous variable one more strip, never
## divided, whose cells are split along the other variable as the cells of a
## category are.
##
## Two categorical variables take the plain estimate from their table of
## weighted counts.  Otherwise the estimate is the adaptive partitioning of
## Darbellay and Vajda on ranks: a cell is tested on 2 by 2 and 4 by 4 parts
## at the weighted quantiles of the strips it spans, by a chi-square statistic
## at the 3% level, and split 2 by 2 while either is significant; a categorical
## variable is never divided, the cells along each of its categories being
## tested and split on their own.  Equal values are never parted.  An estimate
## below 1e-12, what rounding leaves of an exact zero, is returned as 0.
##
## This is an internal helper of @code{fscmrmr} and @code{fsrmrmr}.  Do NOT
## call it directly.
## @end deftypefn

function I = mutualInfo (a, acat, b, bcat, g, w, Prior, UseMissing)

  ## Observations used and their weights, summing to their number
  if (UseMissing)
    use = true (rows (a), 1);
  else
    use = ! (isnan (a) | isnan (b));
  endif
  a = a(use);
  b = b(use);
  wt = w(use);
  gt = g(use);
  if (! isempty (Prior))
    for k = 1:numel (Prior)
      m = gt == k;
      if (any (m) && sum (wt(m)) > 0)
        wt(m) = Prior(k) * wt(m) / sum (wt(m));
      endif
    endfor
  endif
  if (! (sum (wt) > 0))
    I = 0;
    return;
  endif
  wt = wt / sum (wt) * numel (wt);

  ## The missing values of a categorical variable are one more category
  if (acat)
    a(isnan (a)) = max ([0; a]) + 1;
  endif
  if (bcat)
    b(isnan (b)) = max ([0; b]) + 1;
  endif

  if (acat && bcat)
    I = plainInfo (a, b, wt);
  elseif (bcat)
    I = stripInfo (a, b, wt, 1:max (b), true);
  elseif (acat)
    I = stripInfo (b, a, wt, 1:max (a), true);
  else
    I = cellInfo (a, b, wt);
  endif

  if (I < 1e-12)
    I = 0;
  endif

endfunction

## The plain estimate from the table of weighted counts
function I = plainInfo (a, b, wt)

  P = accumarray ([a, b], wt);
  P /= sum (P(:));
  Q = sum (P, 2) * sum (P, 1);
  k = P > 0;
  I = sum (P(k) .* log (P(k) ./ Q(k)));

endfunction

## The terms of the categories levs of g along the continuous x, the cells
## along each category tested and split on their own; the missing values of x
## are one more strip, never divided, whose cells with those categories count
## when incMiss is true
function I = stripInfo (x, g, wt, levs, incMiss)

  W = sum (wt);
  pg = accumarray (g, wt, [max(g), 1]) / W;
  I = 0;

  ## The strip of missing values
  miss = isnan (x);
  if (incMiss && any (miss))
    pm = sum (wt(miss)) / W;
    Pm = accumarray (g(miss), wt(miss), [numel(pg), 1]) / W;
    for k = levs
      if (Pm(k) > 0)
        I += Pm(k) * log (Pm(k) / (pm * pg(k)));
      endif
    endfor
  endif

  ## The known values in order, their cumulative weights, and the positions
  ## before which a cut may fall, where the value changes
  [xs, o] = sort (x(! miss));
  gs = g(! miss)(o);
  ws = wt(! miss)(o);
  nk = numel (xs);
  if (nk == 0)
    return;
  endif
  cw = [0; cumsum(ws)];
  okcut = [true; diff(xs) > 0; true];
  thr = chi2inv (0.97, [1, 3]);

  for lev = levs
    if (pg(lev) == 0)
      continue;
    endif
    stack = [1, nk];
    while (! isempty (stack))
      lo = stack(end,1);
      hi = stack(end,2);
      stack(end,:) = [];
      sw = cw(hi+1) - cw(lo);
      inLev = find (gs(lo:hi) == lev) + lo - 1;
      m = sum (ws(inLev));
      if (m == 0)
        continue;
      endif

      ## Tested on 2 and on 4 parts at the quantiles of the strip
      split = false;
      for s = [2, 4]
        e = stripCuts (lo, hi, s, cw, ws, okcut);
        if (numel (unique (e)) < 3)
          continue;
        endif
        N = zeros (s, 1);
        for i = 1:s
          N(i) = sum (ws(inLev(inLev >= e(i) & inLev < e(i+1))));
        endfor
        E = m * (cw(e(2:end)) - cw(e(1:end-1))) / sw;
        k = E > 0;
        if (sum ((N(k) - E(k)) .^ 2 ./ E(k)) > thr(s / 2))
          split = true;
          break;
        endif
      endfor

      e = stripCuts (lo, hi, 2, cw, ws, okcut);
      if (split && e(2) > lo && e(2) <= hi)
        stack = [stack; lo, e(2)-1; e(2), hi];
      else
        I += (m / W) * log (m / (sw * pg(lev)));
      endif
    endwhile
  endfor

endfunction

## Two continuous variables: the rectangular cells of their ranks, each
## tested on 2 by 2 and 4 by 4 parts at the quantiles of the strips it spans
## and split 2 by 2 while dependent; the strip of missing values of either is
## a category of its axis, its cells split along the other
function I = cellInfo (a, b, wt)

  I = 0;
  ka = ! isnan (a);
  kb = ! isnan (b);

  ## The cells along the strips of missing values, the cell missing both
  ## counted once
  if (any (! ka))
    I += stripInfo (b, 1 + ! ka, wt, 2, true);
  endif
  if (any (! kb))
    I += stripInfo (a, 1 + ! kb, wt, 2, false);
  endif

  ## Positions of the known values in order along each variable, the strips
  ## taking in every observation known for that variable
  W = sum (wt);
  [as, oa] = sort (a(ka));
  wa = wt(ka)(oa);
  ra = zeros (rows (a), 1);
  ra(find (ka)(oa)) = 1:numel (oa);
  [bs, ob] = sort (b(kb));
  wb = wt(kb)(ob);
  rb = zeros (rows (b), 1);
  rb(find (kb)(ob)) = 1:numel (ob);
  cwa = [0; cumsum(wa)];
  cwb = [0; cumsum(wb)];
  oka = [true; diff(as) > 0; true];
  okb = [true; diff(bs) > 0; true];
  thr = chi2inv (0.97, [3, 15]);

  both = find (ka & kb);
  if (isempty (both))
    return;
  endif
  ## A stack of cells, each its position ranges and its observations
  stack = {[1, numel(oa), 1, numel(ob)], both};
  while (! isempty (stack))
    c = stack{end,1};
    in = stack{end,2};
    stack(end,:) = [];
    m = sum (wt(in));
    if (m == 0)
      continue;
    endif
    swa = cwa(c(2)+1) - cwa(c(1));
    swb = cwb(c(4)+1) - cwb(c(3));

    split = false;
    for s = [2, 4]
      ea = stripCuts (c(1), c(2), s, cwa, wa, oka);
      eb = stripCuts (c(3), c(4), s, cwb, wb, okb);
      if (numel (unique (ea)) < 3 || numel (unique (eb)) < 3)
        continue;
      endif
      ia = sum (ra(in) >= ea(2:end-1), 2) + 1;
      ib = sum (rb(in) >= eb(2:end-1), 2) + 1;
      N = accumarray ([ia, ib], wt(in), [s, s]);
      fa = (cwa(ea(2:end)) - cwa(ea(1:end-1))) / swa;
      fb = (cwb(eb(2:end)) - cwb(eb(1:end-1))) / swb;
      E = m * fa * fb';
      k = E > 0;
      if (sum ((N(k) - E(k)) .^ 2 ./ E(k)) > thr(s / 2))
        split = true;
        break;
      endif
    endfor

    ea = unique (stripCuts (c(1), c(2), 2, cwa, wa, oka));
    eb = unique (stripCuts (c(3), c(4), 2, cwb, wb, okb));
    if (split && (numel (ea) > 2 || numel (eb) > 2))
      for i = 1:numel (ea) - 1
        for j = 1:numel (eb) - 1
          sub = in(ra(in) >= ea(i) & ra(in) < ea(i+1)
                   & rb(in) >= eb(j) & rb(in) < eb(j+1));
          stack(end+1,:) = {[ea(i), ea(i+1)-1, eb(j), eb(j+1)-1], sub};
        endfor
      endfor
    else
      I += (m / W) * log (m * W / (swa * swb));
    endif
  endwhile

endfunction

## The s + 1 edges dividing positions lo to hi into s parts of equal weight,
## part i holding positions e(i) to e(i+1) - 1: a position falls below a
## quantile when the middle of its weight does, and an edge where the value
## does not change moves to the nearest one where it does
function e = stripCuts (lo, hi, s, cw, ws, okcut)

  e = [lo, zeros(1, s - 1), hi + 1];
  mid = cw(lo:hi) + ws(lo:hi) / 2 - cw(lo);
  sw = cw(hi+1) - cw(lo);
  for j = 1:s-1
    e(j+1) = lo + sum (mid <= j * sw / s);
    if (! okcut(e(j+1)))
      cand = find (okcut(lo:hi+1)) + lo - 1;
      [~, i] = min (abs (cand - e(j+1)));
      e(j+1) = cand(i);
    endif
  endfor
  e = sort (e);

endfunction
