#ifndef sort_h
#define sort_h
#include "logger.h"

//! Custom bucket sort for body and cell structures
class Sort : public Logger {
private:
  std::vector<int> bucket;                                      //!< Bucket for sorting
  int max_level_seen = -1;                                      // ★最大レベルを保持する変数を追加 by HK

//! Get bucket size for sorting
  template<typename T>
  void getBucketSize(T &values, int begin, int end, bigint &Imin, int &numBucket) {
    typename T::iterator V0 = values.begin()+begin;             // Get begin iterator
    typename T::iterator VN = values.begin()+end;               // Get end iterator
    Imin = V0->ICELL;                                           // Initialize minimum index
    bigint Imax = V0->ICELL;                                    // Initialize maximum index
    for( typename T::iterator V=V0; V!=VN; ++V ) {              // Loop over vector
      if     ( V->ICELL < Imin ) Imin = V->ICELL;               //  Set minimum index
      else if( V->ICELL > Imax ) Imax = V->ICELL;               //  Set maximum index
    }                                                           // End loop over vector
    numBucket = Imax - Imin + 1;                                // Use range of indices as bucket size
    if( numBucket > int(bucket.size()) ) {                      // If bucket size needs to be enlarged
      bucket.resize(numBucket);                                 //  Resize bucket vector
    }                                                           // Endif for resize
  }

//! Bucket sort for small indices
  template<typename T>
  void sortICELL(T &values, T &buffer, bigint Imin,
                 int numBucket, bool ascend, int begin, int end) {
    startTimer("Fill bucket  ");                                // Start timer
    for( int i=0; i!=numBucket; ++i ) bucket[i] = 0;            // Initialize bucket
    for( int i=begin; i!=end; ++i ) bucket[values[i].ICELL-Imin]++;// Fill bucket
    for( int i=1; i!=numBucket; ++i ) bucket[i] += bucket[i-1]; // Scan bucket
    stopTimer("Fill bucket  ");                                 // Stop timer
    startTimer("Empty bucket ");                                // Start timer
    for( int i=end-1; i>=begin; --i ) {                         // Loop over data backwards
      bucket[values[i].ICELL-Imin]--;                           //  Empty bucket
      int inew = bucket[values[i].ICELL-Imin]+begin;            //  Permutation index
      buffer[inew] = values[i];                                 //  Fill buffer
    }                                                           // End loop over data
    stopTimer("Empty bucket ");                                 // Stop timer
    startTimer("Copy value   ");                                // Start timer
    if( ascend ) {                                              // If sorting in ascending order
#pragma omp parallel for num_threads(4)
      for( int i=begin; i<end; ++i ) values[i] = buffer[i];     //  Copy back bodiess in order
    } else {                                                    // If sorting in descending order
#pragma omp parallel for num_threads(4)
      for( int i=begin; i<end; ++i ) values[end-i+begin-1] = buffer[i];// Copy back bodiess in reverse order
    }                                                           // Endif for sorting order
    stopTimer("Copy value   ");                                 // Stop timer
  }

public:
//! Sort bodies accoring to cell index
  void sortBodies(Bodies &bodies, Bodies &buffer, bool ascend=true, int begin=0, int end=0) {
    startTimer("Sort bodies  ");                                // Start timer
    if( bodies.size() == 0 ) return;                            // Don't do anything if vector is empty
    if( end == 0 ) end = bodies.size();                         // Default range is the whole vector
    int numBucket = 0;                                          // Initialize bucket size
    bigint Imin = 0;                                            // Initialize minimum index
    getBucketSize(bodies,begin,end,Imin,numBucket);             // Get bucket size for sorting
    stopTimer("Sort bodies  ");                                 // Stop timer
    sortICELL(bodies,buffer,Imin,numBucket,ascend,begin,end);   // Call bucket sort for small indices
  }

//! Sort cells according to cell index
  void sortCells(Cells &cells, Cells &buffer, bool ascend=true, int begin=0, int end=0) {
    startTimer("Sort cells   ");                                // Start timer
    if( cells.size() == 0 ) return;                             // Don't do anything if vector is empty
    if( end == 0 ) end = cells.size();                          // Default rage is the whole vector
    int numBucket = 0;                                          // Initialize bucket size
    bigint Imin = 0;                                            // Initialize minimum index
    getBucketSize(cells,begin,end,Imin,numBucket);              // Get bucket size for sorting
    stopTimer("Sort cells   ");                                 // Stop timer
    //if (buffer.size() < cells.size()) {
      //---
      // --- 最大レベルの監視と表示のロジック ---
      // 1. 現在のセルのレベルを計算
      bigint temp_index = cells[begin].ICELL;
      int current_level = -1;
      while( temp_index >= 0 ) {
        current_level++;
        temp_index -= (bigint(1) << 3 * current_level);
      }
      // 2. 過去最大を更新した場合のみ出力
      if (current_level > max_level_seen) {
      max_level_seen = current_level;
      printf("\n[MAX LEVEL UPDATED] New Max Level: %d (cells.size: %zu, ICELL: %ld)\n", 
              max_level_seen, cells.size(), (long)cells[begin].ICELL);
      }
      //printf("Debug: cells.size = %zu, buffer.size = %zu\n", cells.size(), buffer.size());
      //printf("Debug: Buffer full! Current: %zu, Required: %zu, Level: %d, ICELL: %ld\n", 
      //        buffer.size(), cells.size(), current_level, (long)cells[begin].ICELL);
      //---
      //buffer.resize(cells.size() * 2);                          // 足りなければその場で拡張する
    //}
    assert( buffer.size() >= cells.size() );                    // Check sort buffer size
    sortICELL(cells,buffer,Imin,numBucket,ascend,begin,end);    // Call bucket sort for small indices
  }
};

#endif
