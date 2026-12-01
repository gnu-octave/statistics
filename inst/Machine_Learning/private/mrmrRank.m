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
## @deftypefn {Private Function} {[@var{idx}, @var{scores}, @var{tMI}] =} mrmrRank (@var{X}, @var{iscat}, @var{y}, @var{ycat}, @var{g}, @var{w}, @var{Prior}, @var{UseMissing})
## Rank predictors by minimum redundancy and maximum relevance.
##
## @var{X} holds the predictors, NaN where missing, its categorical columns,
## marked by the logical row vector @var{iscat}, holding category codes.
## @var{y} is the response, categorical when @var{ycat} is true.  @var{g},
## @var{w}, @var{Prior} and @var{UseMissing} are passed to @code{mutualInfo}
## with every pair.
##
## The relevance of a predictor is its mutual information with @var{y}, its
## redundancy the mean of its mutual information with the predictors ranked.
## The first predictor is the one of largest relevance; then the predictors of
## nonzero relevance and zero redundancy, by relevance; then, one at a time,
## the predictor of nonzero relevance whose relevance over redundancy is the
## largest; last those of zero relevance, in column order.  Each scores the
## value it was chosen on, its relevance or the quotient, and those of zero
## relevance 0.  Ties keep the column order.  @var{tMI} is the time spent
## estimating mutual information, in seconds.
##
## This is an internal helper of @code{fscmrmr} and @code{fsrmrmr}.  Do NOT
## call it directly.
## @end deftypefn

function [idx, scores, tMI] = mrmrRank (X, iscat, y, ycat, g, w, Prior, ...
                                        UseMissing)

  p = columns (X);
  tMI = 0;
  rel = zeros (1, p);
  for j = 1:p
    t = tic ();
    rel(j) = mutualInfo (X(:,j), iscat(j), y, ycat, g, w, Prior, UseMissing);
    tMI += toc (t);
  endfor

  ## The redundancy of a predictor left is the sum of its mutual information
  ## with those ranked, divided by their number
  scores = zeros (1, p);
  idx = zeros (1, 0);
  left = 1:p;
  redSum = zeros (1, p);
  if (any (rel > 0))
    [~, j] = max (rel);
    scores(j) = rel(j);
    idx(end+1) = j;
    left(left == j) = [];
  endif
  while (any (rel(left) > 0))
    ## Mutual information of each relevant predictor left with the last
    ## predictor ranked
    jl = idx(end);
    for j = left(rel(left) > 0)
      t = tic ();
      redSum(j) += mutualInfo (X(:,j), iscat(j), X(:,jl), iscat(jl), g, ...
                               w, Prior, UseMissing);
      tMI += toc (t);
    endfor
    cand = left(rel(left) > 0);
    red = redSum(cand) / numel (idx);
    free = red == 0;
    if (any (free))
      cand = cand(free);
      [~, k] = max (rel(cand));
      scores(cand(k)) = rel(cand(k));
    else
      miq = rel(cand) ./ red;
      [~, k] = max (miq);
      scores(cand(k)) = miq(k);
    endif
    idx(end+1) = cand(k);
    left(left == cand(k)) = [];
  endwhile
  idx = [idx, left];

endfunction
