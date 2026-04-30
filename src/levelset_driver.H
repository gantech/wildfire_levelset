#ifndef LEVELSET_DRIVER_H
#define LEVELSET_DRIVER_H

#include <functional>
#include <string>
#include <vector>

using PhiCallback = std::function<void(int, double, const std::vector<double>&,
									   int, int,
									   double, double, double, double)>;

int run_levelset_with_argv(int argc, char* argv[]);
int run_levelset_with_input_file(const std::string& input_file);
int run_levelset_with_input_file_callback(const std::string& input_file,
										  int callback_interval,
										  const PhiCallback& callback);

#endif
