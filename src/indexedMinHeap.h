#ifndef INDEXED_MIN_HEAP_H
#define INDEXED_MIN_HEAP_H

#include <cstddef>
#include <limits>
#include <stdexcept>
#include <utility>
#include <vector>

class IndexedMinHeap {
public:
    struct Entry {
        int node;
        double value;
    };

    explicit IndexedMinHeap(std::size_t nodeCount)
        : positions_(nodeCount, notInHeap()) {}

    bool empty() const noexcept {
        return heap_.empty();
    }

    std::size_t size() const noexcept {
        return heap_.size();
    }

    void insertOrUpdate(int node, double value) {
        checkNode(node);
        const std::size_t position = positions_[static_cast<std::size_t>(node)];

        if (position == notInHeap()) {
            heap_.push_back({node, value});
            const std::size_t newPosition = heap_.size() - 1;
            positions_[static_cast<std::size_t>(node)] = newPosition;
            bubbleUp(newPosition);
            return;
        }

        const double oldValue = heap_[position].value;
        heap_[position].value = value;

        if (value < oldValue) {
            bubbleUp(position);
        } else if (value > oldValue) {
            bubbleDown(position);
        }
    }

    Entry popMin() {
        if (heap_.empty()) {
            throw std::runtime_error("Cannot pop from an empty heap.");
        }

        const Entry root = heap_.front();
        positions_[static_cast<std::size_t>(root.node)] = notInHeap();

        if (heap_.size() == 1) {
            heap_.pop_back();
            return root;
        }

        heap_.front() = heap_.back();
        heap_.pop_back();
        positions_[static_cast<std::size_t>(heap_.front().node)] = 0;
        bubbleDown(0);

        return root;
    }

private:
    static constexpr std::size_t notInHeap() noexcept {
        return std::numeric_limits<std::size_t>::max();
    }

    void checkNode(int node) const {
        if (node < 0 || static_cast<std::size_t>(node) >= positions_.size()) {
            throw std::out_of_range("Heap node index is outside the configured range.");
        }
    }

    void swapEntries(std::size_t first, std::size_t second) {
        std::swap(heap_[first], heap_[second]);
        positions_[static_cast<std::size_t>(heap_[first].node)] = first;
        positions_[static_cast<std::size_t>(heap_[second].node)] = second;
    }

    void bubbleUp(std::size_t position) {
        while (position > 0) {
            const std::size_t parent = (position - 1) / 2;
            if (!(heap_[position].value < heap_[parent].value)) {
                break;
            }
            swapEntries(position, parent);
            position = parent;
        }
    }

    void bubbleDown(std::size_t position) {
        const std::size_t n = heap_.size();

        while (true) {
            const std::size_t left = 2 * position + 1;
            if (left >= n) {
                break;
            }

            const std::size_t right = left + 1;
            std::size_t child = left;

            // Preserve the legacy heap's tie behaviour when both children exist:
            // use the right child unless the left child is strictly smaller.
            if (right < n && !(heap_[left].value < heap_[right].value)) {
                child = right;
            }

            if (!(heap_[child].value < heap_[position].value)) {
                break;
            }

            swapEntries(position, child);
            position = child;
        }
    }

    std::vector<Entry> heap_;
    std::vector<std::size_t> positions_;
};

#endif // INDEXED_MIN_HEAP_H
