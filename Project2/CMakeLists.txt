cmake_minimum_required(VERSION 3.20)
project(Pro2Exercise)

set(CMAKE_CXX_STANDARD 17)

# ── Project 2: E-Commerce System ──────────────────────────────
add_executable(ECommerceSystem
		TinyProject_Project2.cpp
		TinyProject_Project2.h
		Product.cpp
		Product.h
		User.cpp
		User.h
		ShoppingCart.cpp
		ShoppingCart.h
		Order.cpp
		Order.h
		RecommendationEngine.cpp
		RecommendationEngine.h
		FileManager.cpp
		FileManager.h
		ECommerceSystem.cpp
		ECommerceSystem.h
)