// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#pragma once

#include <cstdint>
#include <vector>

#include "SiteView.h"
#include "odb/dbTypes.h"
#include "odb/geom.h"

namespace odb {
class dbBlock;
}

namespace opt {

// Free sites on the host. Collects the changes for the GPU.
class SiteGrid
{
 public:
  void build(odb::dbBlock* block);
  SiteView view() const;
  const std::vector<int>& rows() const { return row_y_; }
  const std::vector<uint8_t>& used() const { return used_; }

  void mark(int row, int site, int width, bool used);
  odb::Point center(int row, int site, int width) const;
  odb::dbOrientType orient(int row) const { return orients_[row]; }
  // Row and first site of a box. Row is -1 if it is off the grid.
  SiteView::Place place(const odb::Rect& box) const;

  std::vector<int> takeChanges(std::vector<uint8_t>& values);

 private:
  int num_sites_ = 0;
  int x_ = 0;
  int spacing_ = 1;
  int height_ = 1;
  std::vector<int> row_y_;
  std::vector<odb::dbOrientType> orients_;
  std::vector<uint8_t> used_;
  std::vector<int> changes_;
};

}  // namespace opt
