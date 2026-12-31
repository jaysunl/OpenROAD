// SPDX-License-Identifier: BSD-3-Clause
// Copyright (c) 2026, The OpenROAD Authors

#include "SiteGrid.h"

#include <algorithm>
#include <limits>
#include <utility>
#include <vector>

#include "odb/db.h"

namespace opt {

void SiteGrid::build(odb::dbBlock* block)
{
  row_y_.clear();
  orients_.clear();
  changes_.clear();
  std::vector<odb::dbRow*> rows(block->getRows().begin(),
                                block->getRows().end());
  std::ranges::stable_sort(
      rows, {}, [](odb::dbRow* row) { return row->getBBox().yMin(); });
  int x_max = std::numeric_limits<int>::min();
  x_ = std::numeric_limits<int>::max();
  for (odb::dbRow* row : rows) {
    const odb::Rect box = row->getBBox();
    x_ = std::min(x_, box.xMin());
    x_max = std::max(x_max, box.xMax());
    spacing_ = std::max<int>(row->getSpacing(), 1);
    height_ = std::max(box.dy(), 1);
    if (row_y_.empty() || row_y_.back() != box.yMin()) {
      row_y_.push_back(box.yMin());
      orients_.push_back(row->getOrient());
    }
  }
  num_sites_ = rows.empty() ? 0 : (x_max - x_) / spacing_;
  used_.assign(row_y_.size() * num_sites_, 1);

  auto fill = [&](const odb::Rect& box, bool used) {
    auto row = std::ranges::upper_bound(row_y_, box.yMin() - height_);
    for (; row != row_y_.end() && *row < box.yMax(); ++row) {
      const int begin = std::max((box.xMin() - x_) / spacing_, 0);
      const int end
          = std::min((box.xMax() - x_ + spacing_ - 1) / spacing_, num_sites_);
      if (begin < end) {
        const size_t first
            = (row - row_y_.begin()) * static_cast<size_t>(num_sites_);
        std::fill(
            used_.begin() + first + begin, used_.begin() + first + end, used);
      }
    }
  };
  for (odb::dbRow* row : rows) {
    fill(row->getBBox(), false);
  }
  for (odb::dbInst* inst : block->getInsts()) {
    if (inst->isPlaced()) {
      fill(inst->getBBox()->getBox(), true);
    }
  }
  for (odb::dbBlockage* blockage : block->getBlockages()) {
    fill(blockage->getBBox()->getBox(), true);
  }
}

SiteView SiteGrid::view() const
{
  return {static_cast<int>(row_y_.size()),
          num_sites_,
          x_,
          spacing_,
          height_,
          row_y_.data(),
          used_.data()};
}

void SiteGrid::mark(int row, int site, int width, bool used)
{
  for (int i = site; i < site + width; i++) {
    const int index = row * num_sites_ + i;
    used_[index] = used;
    changes_.push_back(index);
  }
}

odb::Point SiteGrid::center(int row, int site, int width) const
{
  return {x_ + site * spacing_ + width * spacing_ / 2,
          row_y_[row] + height_ / 2};
}

SiteView::Place SiteGrid::place(const odb::Rect& box) const
{
  const auto row = std::ranges::lower_bound(row_y_, box.yMin());
  if (row == row_y_.end() || *row != box.yMin() || box.xMin() < x_
      || box.dy() != height_) {
    return {};
  }
  return {
      static_cast<int>(row - row_y_.begin()), (box.xMin() - x_) / spacing_, 0};
}

std::vector<int> SiteGrid::takeChanges(std::vector<uint8_t>& values)
{
  std::ranges::sort(changes_);
  changes_.erase(std::unique(changes_.begin(), changes_.end()), changes_.end());
  values.clear();
  for (const int index : changes_) {
    values.push_back(used_[index]);
  }
  return std::exchange(changes_, {});
}

}  // namespace opt
