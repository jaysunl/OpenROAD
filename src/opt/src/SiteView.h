// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstddef>
#include <cstdint>

#include "TimerKernels.h"

namespace opt {

// Core rows and sites. All rows have the same height.
struct SiteView
{
  int num_rows;
  int num_sites;  // per row
  int x;
  int spacing;
  int height;
  const int* row_y;     // [row]
  const uint8_t* used;  // [row][site]

  struct Place
  {
    int row = -1;
    int site = 0;
    int distance = 0;
  };

  OPT_HD bool isFree(int row, int site, int width) const
  {
    if (site < 0 || site + width > num_sites) {
      return false;
    }
    const uint8_t* sites = used + static_cast<size_t>(row) * num_sites;
    for (int i = site; i < site + width; i++) {
      if (sites[i]) {
        return false;
      }
    }
    return true;
  }

  OPT_HD int findRow(int y) const
  {
    int low = 0;
    int high = num_rows;
    while (low < high) {
      const int middle = (low + high) / 2;
      if (row_y[middle] <= y) {
        low = middle + 1;
      } else {
        high = middle;
      }
    }
    return low - 1;
  }

  // Free sites closest to a point. Row is -1 if there are none.
  OPT_HD Place find(int width,
                    int center_x,
                    int center_y,
                    int max_distance) const
  {
    Place best;
    best.distance = max_distance + 1;
    const int first_row = findRow(center_y);
    const int target_x = center_x - width * spacing / 2;
    const int target = (target_x - x) / spacing;
    for (int step = 0; step < 2 * num_rows; step++) {
      const int row = first_row + (step & 1 ? (step + 1) / 2 : -(step / 2));
      if (step > 1 && (step / 2 - 1) * height > best.distance) {
        break;
      }
      if (row < 0 || row >= num_rows) {
        continue;
      }
      const int dy = distance(row_y[row] + height / 2, center_y);
      for (int i = 0; dy + (i - 1) * spacing < best.distance; i++) {
        for (const int site : {target + i, target - i}) {
          const int d = dy + distance(x + site * spacing, target_x);
          if (d < best.distance && isFree(row, site, width)) {
            best = {row, site, d};
          }
        }
      }
    }
    return best;
  }

 private:
  OPT_HD static int distance(int a, int b) { return a > b ? a - b : b - a; }
};

}  // namespace opt
