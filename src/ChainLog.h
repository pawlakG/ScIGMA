// Messages of the COMPASS chains (written for ScIGMA).
//
// The R API, Rcpp::Rcout included, may only be called from the main thread
// (Writing R Extensions, section "OpenMP support"), and the chains run in
// OpenMP threads: a chain that printed through Rcpp::Rcout could deadlock the
// R session. Each chain therefore writes its messages into its own ChainLog;
// compass_rcpp.cpp keeps their text when the chain ends and prints it from the
// main thread, after the parallel loop.
//
// The thread only holds a pointer to the log of the chain that it runs. A
// thread_local object with a destructor would be destroyed when OpenMP ends a
// thread, which it does when a run uses fewer threads than the one before.

#ifndef SCIGMA_CHAINLOG_H
#define SCIGMA_CHAINLOG_H

#include <sstream>
#include <stdexcept>
#include <string>

// Log in use in the calling thread, null outside the life of a ChainLog.
inline std::ostringstream*& scigma_current_log() {
    static thread_local std::ostringstream* current = nullptr;
    return current;
}

// Receives the messages of the calling thread as long as it lives.
class ChainLog {
public:
    ChainLog() : previous(scigma_current_log()) { scigma_current_log() = &buffer; }
    ~ChainLog() { scigma_current_log() = previous; }
    ChainLog(const ChainLog&) = delete;
    ChainLog& operator=(const ChainLog&) = delete;
    std::string text() const { return buffer.str(); }

private:
    std::ostringstream buffer;
    std::ostringstream* previous;
};

// Stream for the messages of the calling thread.
inline std::ostringstream& scigma_log() {
    if ( scigma_current_log() == nullptr ) {
        throw std::logic_error("no ChainLog in this thread.");
    }
    return *scigma_current_log();
}

#endif
