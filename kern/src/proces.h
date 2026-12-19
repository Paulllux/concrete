// Het nummer van dit proces: onderscheidt tijdelijke bestanden van runners die tegelijk lopen.
#pragma once
#ifdef _WIN32
#include <process.h>
inline unsigned long proces_id() { return static_cast<unsigned long>(_getpid()); }
#else
#include <unistd.h>
inline unsigned long proces_id() { return static_cast<unsigned long>(getpid()); }
#endif
