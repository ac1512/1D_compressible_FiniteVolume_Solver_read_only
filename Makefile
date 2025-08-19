# Compiler to use
CXX = g++

# Compiler flags
CXXFLAGS = -std=c++17 -O3 -Wall -Wextra -Wno-unused-parameter -I $(INC_DIR)

# Target executable name
TARGET = program

# Directories
SRC_DIR = src
INC_DIR = include
OBJ_DIR = obj

# Source files (all .cpp files in SRC_DIR)
SOURCES = $(wildcard $(SRC_DIR)/*.cpp)

# Object files (generated from source files, placed in OBJ_DIR)
OBJECTS = $(patsubst $(SRC_DIR)/%.cpp,$(OBJ_DIR)/%.o,$(SOURCES))


# Header files (all .hpp files in INC_DIR)
HEADERS = $(wildcard $(INC_DIR)/*.hpp)


# Default target
all: $(TARGET)

# Link object files to create executable
$(TARGET): $(OBJECTS)
	$(CXX) $(OBJECTS) -o $(TARGET)

# Compile source files to object files
$(OBJ_DIR)/%.o: $(SRC_DIR)/%.cpp $(HEADERS) | $(OBJ_DIR)
	$(CXX) $(CXXFLAGS) -c $< -o $@

# Create object directory if it doesn't exist
$(OBJ_DIR):
	mkdir -p $(OBJ_DIR)

# Clean up generated files
clean:
	rm -rf $(OBJ_DIR) $(TARGET)

# Phony targets (not actual files)
.PHONY: all clean